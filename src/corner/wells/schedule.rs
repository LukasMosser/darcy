use super::{Control, Interval, Perf, Well};
use crate::corner::{Grid, Reservoir};
use crate::deck::{calendar_day, num, Input};
use std::collections::HashMap;
use std::path::Path;

fn field<'a>(r: &[&'a str], n: usize, default: &'a str) -> &'a str {
    r.get(n)
        .copied()
        .filter(|s| !s.is_empty())
        .unwrap_or(default)
}

fn index(s: &str, bound: usize) -> Result<usize, String> {
    s.parse::<usize>()
        .ok()
        .filter(|&v| v > 0 && v <= bound)
        .map(|v| v - 1)
        .ok_or_else(|| format!("invalid completion index {s:?}, expected 1..={bound}"))
}

fn shut(status: &str) -> Result<bool, String> {
    match status {
        "SHUT" => Ok(true),
        "OPEN" => Ok(false),
        _ => Err(format!("unsupported well or connection status {status}")),
    }
}

impl Well {
    fn welopen(&mut self, r: &[&str], grid: &Grid) -> Result<(), String> {
        let closed = shut(field(r, 1, "OPEN"))?;
        // Default selectors change the well, preserving individual states.
        // Explicit zero coordinates select *all* connections on Norne.
        if r.iter().skip(2).all(|s| s.is_empty()) {
            self.shut = closed;
            return Ok(());
        }
        let mut selector = [0usize; 5];
        for (n, value) in selector.iter_mut().enumerate() {
            *value = field(r, n + 2, "0")
                .parse()
                .map_err(|_| format!("invalid WELOPEN selector for {}", self.name))?;
        }
        let [i, j, k, first, last] = selector;
        let [nx, ny, nz] = grid.dims;
        if i > nx || j > ny || k > nz || (last != 0 && first > last) || r.len() > 7 {
            return Err(format!("invalid WELOPEN range for {}", self.name));
        }
        // No COMPLUMP support. Completion numbers are the original
        // one-based COMPDAT ordinals, including shut connections.
        for (n, p) in self.perf.iter_mut().enumerate() {
            let g = grid.cells[p.cell].global;
            if (i == 0 || i - 1 == g % nx)
                && (j == 0 || j - 1 == (g / nx) % ny)
                && (k == 0 || k - 1 == g / (nx * ny))
                && n + 1 >= first
                && (last == 0 || n < last)
            {
                p.shut = closed;
            }
        }
        Ok(())
    }
}

impl Interval {
    fn record(&mut self, key: &str, r: &[&str], grid: &Grid) -> Result<(), String> {
        let name = r[0];
        let well = self.wells.iter_mut().find(|w| w.name == name);
        if key == "WELSPECS" {
            if name.is_empty() || well.is_some() || field(r, 9, "YES") != "YES" {
                return Err(format!("unsupported WELSPECS for {name:?}"));
            }
            self.wells.push(Well {
                name: name.to_owned(),
                datum: r
                    .get(4)
                    .filter(|s| !s.is_empty())
                    .map(|s| num(s))
                    .transpose()?,
                ..Default::default()
            });
            return Ok(());
        }
        let w = well.ok_or_else(|| format!("{key} before WELSPECS for {name}"))?;
        if key == "WELOPEN" {
            return w.welopen(r, grid);
        }
        if key == "WCONPROD" {
            if field(r, 1, "") != "SHUT" || r.iter().skip(2).any(|s| !s.is_empty()) {
                return Err(format!("only WCONPROD SHUT supported for {name}"));
            }
            w.shut = true;
            return Ok(());
        }
        if key == "WCONINJE" {
            w.shut = shut(field(r, 2, "OPEN"))?;
            w.control = match field(r, 1, "") {
                "GAS" => Control::GasRate,
                "WATER" | "WAT" => Control::WaterRate,
                phase => return Err(format!("unsupported WCONINJE phase {phase} for {name}")),
            };
            if field(r, 3, "") != "RATE"
                || !field(r, 5, "").is_empty()
                || r.iter().skip(7).any(|s| !s.is_empty())
            {
                return Err(format!("expected WCONINJE RATE and BHP limit for {name}"));
            }
            w.target = num(field(r, 4, ""))?;
            w.limit = num(field(r, 6, "6895"))?;
            if w.target < 0. || w.limit <= 0. {
                return Err(format!(
                    "expected nonnegative injection rate and positive BHP limit for {name}"
                ));
            }
            return Ok(());
        }
        if key == "WTRACER" {
            if !self.sea_declared
                || field(r, 1, "") != "SEA"
                || r.iter().skip(3).any(|s| !s.is_empty())
            {
                return Err(format!(
                    "expected a declared SEA water tracer and explicit WTRACER concentration for {name}"
                ));
            }
            w.sea = num(field(r, 2, ""))?;
            if w.sea < 0. {
                return Err(format!("negative WTRACER concentration for {name}"));
            }
            return Ok(());
        }
        if key == "WCONHIST" {
            w.shut = shut(field(r, 1, "OPEN"))?;
            w.observed = [
                num(field(r, 3, "0"))?,
                num(field(r, 4, "0"))?,
                num(field(r, 5, "0"))?,
            ];
            w.control = match field(r, 2, "") {
                "RESV" => Control::Voidage,
                "ORAT" if w.observed == [0.; 3] => Control::Stopped,
                mode => return Err(format!("unsupported WCONHIST mode {mode} for {name}")),
            };
            if w.observed.iter().any(|&q| q < 0.) {
                return Err(format!("negative historical production for {name}"));
            }
            return Ok(());
        }
        // Explicit METRIC connection factors already incorporate well path
        // direction, partial penetration, permeability and skin.
        let [nx, ny, nz] = grid.dims;
        let i = index(field(r, 1, ""), nx)?;
        let j = index(field(r, 2, ""), ny)?;
        let k1 = index(field(r, 3, ""), nz)?;
        let k2 = index(field(r, 4, ""), nz)?;
        let closed = shut(field(r, 5, "OPEN"))?;
        let wi = num(field(r, 7, "0"))?;
        if wi <= 0.
            || k2 < k1
            || !matches!(field(r, 12, "Z"), "X" | "Y" | "Z")
            || !field(r, 6, "").is_empty()
            || num(field(r, 11, "0"))? != 0.
        {
            return Err(format!("expected explicit positive COMPDAT factors and default saturation table for {name}"));
        }
        for k in k1..=k2 {
            let cell = grid.local[i + nx * (j + ny * k)];
            if cell == usize::MAX {
                return Err(format!("inactive completion for {name}"));
            }
            if let Some(p) = w.perf.iter_mut().find(|p| p.cell == cell) {
                // A workover can reopen a subset with revised connection
                // factors. Keep the original path order and datum.
                p.shut = closed;
                p.wi = wi;
                continue;
            }
            let depth = grid.cells[cell].depth;
            w.datum.get_or_insert(depth);
            w.perf.push(Perf {
                cell,
                shut: closed,
                wi,
                depth,
                ..Default::default()
            });
        }
        Ok(())
    }

    fn parse(
        &mut self,
        path: &Path,
        grid: &Grid,
        depth: usize,
        schedule: &mut Vec<Interval>,
        count: usize,
    ) -> Result<(), String> {
        if depth > 32 {
            return Err("SCHEDULE INCLUDE nesting exceeds 32".into());
        }
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let text = String::from_utf8_lossy(&bytes);
        let mut src = Input::new(&text);
        if depth == 0 {
            loop {
                match src.next()? {
                    Some((_, "SCHEDULE")) => break,
                    Some(_) => (),
                    None => return Err("missing SCHEDULE".into()),
                }
            }
        }
        while schedule.len() < count {
            let Some((_, key)) = src.next()? else { break };
            match key {
                "NOECHO" | "ECHO" | "/" => (),
                "INCLUDE" => {
                    let file = src.record()?;
                    if file.len() != 1 {
                        return Err("expected SCHEDULE INCLUDE file name".into());
                    }
                    self.parse(
                        &path.with_file_name(file[0]),
                        grid,
                        depth + 1,
                        schedule,
                        count,
                    )?;
                }
                // No THP or group controls in this interval. Consume the
                // unused VFP tables and group definitions without storing them.
                "VFPPROD" | "VFPINJ" => {
                    src.record()?;
                    src.record()?;
                    let mut rows = 1usize;
                    for _ in 0..if key == "VFPPROD" { 4 } else { 1 } {
                        rows = rows
                            .checked_mul(src.record()?.len())
                            .ok_or("VFP axis overflow")?;
                    }
                    for _ in 0..rows {
                        src.runs(|_, _, _| Ok(()))?;
                    }
                }
                "WELSPECS" | "COMPDAT" | "WCONHIST" | "WCONINJE" | "WELOPEN" | "WCONPROD"
                | "GRUPTREE" | "WRFTPLT" | "WTRACER" => loop {
                    let r = src.record()?;
                    if r.is_empty() {
                        break;
                    }
                    if !matches!(key, "GRUPTREE" | "WRFTPLT") {
                        self.record(key, &r, grid)?;
                    }
                },
                "ZIPPY2" | "NETBALAN" | "WPAVE" | "RPTSCHED" => {
                    src.record()?;
                }
                "TUNING" => {
                    let row = src.record()?;
                    self.initial_dt = num(field(&row, 0, "1"))?;
                    self.max_dt = num(field(&row, 1, "365"))?;
                    self.growth = num(field(&row, 4, "3"))?;
                    src.record()?;
                    src.record()?;
                }
                "DRSDT" => self.drsdt = Some(num(field(&src.record()?, 0, ""))?),
                "VAPPARS" => {
                    self.drsdt = None;
                    let r = src.record()?;
                    self.vappars = [num(field(&r, 0, "0"))?, num(field(&r, 1, "0"))?];
                }
                "DATES" => {
                    while schedule.len() < count {
                        let row = src.record()?;
                        if row.is_empty() {
                            break;
                        }
                        let day = ((calendar_day(&row)? - self.start) * 86400.).round() / 86400.;
                        if day <= self.days {
                            return Err("DATES must increase strictly after START".into());
                        }
                        self.days = day;
                        schedule.push(self.snapshot(grid)?);
                    }
                }
                "END" => break,
                _ => {
                    return Err(format!(
                        "unsupported schedule keyword {key} after day {}",
                        self.days
                    ))
                }
            }
        }
        Ok(())
    }

    fn snapshot(&mut self, grid: &Grid) -> Result<Self, String> {
        if self.drsdt.is_some() {
            return Err("active DRSDT not supported in metric history".into());
        }
        if self.initial_dt <= 0. || self.max_dt <= 0. || self.growth < 1. {
            return Err("expected valid TUNING timesteps".into());
        }
        // Apply all edits at this date before testing for a well with no
        // open connections. Only prune the snapshot, keeping the parser's
        // complete well paths for future WELOPEN and COMPDAT records.
        for w in &mut self.wells {
            if !w.perf.is_empty() && w.perf.iter().all(|p| p.shut) {
                w.shut = true;
            }
            if !w.shut && (w.perf.is_empty() || matches!(w.control, Control::Unspecified)) {
                return Err(format!("missing COMPDAT or well controls for {}", w.name));
            }
        }
        let mut result = self.clone();
        let plane = grid.dims[0] * grid.dims[1];
        result.wells.retain_mut(|w| {
            if w.shut {
                result.shut_wells.push(w.name.clone());
                return false;
            }
            // Workovers can add a shallower interval to a vertical leg
            // before a lateral step (C-4H). Traverse columns in order of
            // first appearance and each leg from top to bottom. Only sort
            // the snapshot, so WELOPEN still sees the original ordinals.
            let column = |p: &Perf| grid.cells[p.cell].global % plane;
            let mut first = HashMap::with_capacity(w.perf.len());
            for (i, p) in w.perf.iter().enumerate() {
                first.entry(column(p)).or_insert(i);
            }
            w.perf.retain(|p| !p.shut);
            w.perf.sort_by(|a, b| {
                first[&column(a)]
                    .cmp(&first[&column(b)])
                    .then_with(|| a.depth.total_cmp(&b.depth))
            });
            true
        });
        Ok(result)
    }
}

/// Parse the first count report dates. Each snapshot contains the open
/// wells and completions in effect for its interval plus shut well names.
pub fn read_schedule(
    path: impl AsRef<Path>,
    reservoir: &Reservoir,
    count: usize,
) -> Result<Vec<Interval>, String> {
    if count == 0 {
        return Err("expected at least one report date".into());
    }
    let start = reservoir
        .input
        .records("START")?
        .first()
        .ok_or("missing START")?;
    let mut interval = Interval {
        start: calendar_day(&start.iter().map(String::as_str).collect::<Vec<_>>())?,
        sea_declared: reservoir.input.water_tracers()?,
        initial_dt: 1.,
        max_dt: 365.,
        growth: 3.,
        ..Default::default()
    };
    let mut schedule = Vec::new();
    interval.parse(path.as_ref(), &reservoir.grid, 0, &mut schedule, count)?;
    if schedule.len() != count {
        return Err(format!(
            "requested {count} report dates, found {}",
            schedule.len()
        ));
    }
    Ok(schedule)
}
