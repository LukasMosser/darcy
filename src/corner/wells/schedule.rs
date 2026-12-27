use super::{Control, Interval, Perf, Production, Well};
use crate::corner::{Grid, Reservoir};
use crate::deck::{calendar_day, num, Input};
use std::collections::HashMap;
use std::path::Path;

mod groups;
pub(super) use groups::Groups;

/// Eclipse restart windows are indexed by first declaration, including
/// closed wells and intermediate groups. The numerical snapshot omits both.
#[derive(Default)]
pub(in crate::corner) struct DeclarationOrder {
    pub wells: Vec<(String, String)>,
    pub groups: Vec<(String, String)>,
    pub stop: usize,
    specifications: HashMap<String, Vec<String>>,
    heads: HashMap<String, [usize; 2]>,
    input_order: std::collections::HashSet<String>,
}

impl DeclarationOrder {
    fn group(&mut self, name: &str) {
        if name != "FIELD" && !self.groups.iter().any(|(n, _)| n == name) {
            self.groups.push((name.into(), "FIELD".into()));
        }
    }

    fn record(&mut self, key: &str, r: &[&str]) {
        match key {
            "WELSPECS" => {
                let group = field(r, 1, "FIELD");
                self.group(group);
                if !self.wells.iter().any(|(name, _)| name == r[0]) {
                    self.wells.push((r[0].into(), group.into()));
                }
            }
            "GRUPTREE" => {
                let parent = field(r, 1, "FIELD");
                self.group(r[0]);
                self.group(parent);
                self.groups
                    .iter_mut()
                    .find(|(name, _)| name == r[0])
                    .unwrap()
                    .1 = parent.into();
            }
            "GCONINJE" | "GCONPROD" => self.group(r[0]),
            _ => (),
        }
    }
}

/// WTEST policy for wells automatically closed on physical or economic
/// grounds. Explicit SHUT and STOP instructions never trigger a well test.
#[derive(Debug, Clone, PartialEq)]
pub struct WellTest {
    pub interval: f64,
    pub physical: bool,
    pub economic: bool,
    pub attempts: usize,
    pub start: f64,
}

impl WellTest {
    fn parse(r: &[&str]) -> Result<Self, String> {
        let reasons = field(r, 2, "");
        let interval = num(field(r, 1, ""))?;
        let start = num(field(r, 4, "0"))?;
        if interval <= 0.
            || start < 0.
            || !matches!(reasons, "P" | "E" | "PE" | "EP")
            || r.iter().skip(5).any(|s| !s.is_empty())
        {
            return Err(format!("unsupported WTEST policy for {}", r[0]));
        }
        Ok(Self {
            interval,
            physical: reasons.contains('P'),
            economic: reasons.contains('E'),
            attempts: field(r, 3, "0")
                .parse()
                .map_err(|_| "invalid WTEST attempts")?,
            start,
        })
    }
}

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

/// Default TRACK ordering follows the nearest I,J location from the wellhead,
/// breaking ties by vertical distance from the previous connection. A new
/// heel can precede every original completion after a workover.
pub(super) fn track(perfs: &mut [Perf], mut head: [usize; 2], ij: impl Fn(usize) -> [usize; 2]) {
    let mut depth = 0.;
    for pos in 0..perfs.len().saturating_sub(1) {
        let distance = |p: &Perf| {
            let [i, j] = ij(p.cell);
            let dx = i.abs_diff(head[0]) as u128;
            let dy = j.abs_diff(head[1]) as u128;
            (dx * dx + dy * dy, (p.depth - depth).abs())
        };
        let mut next = pos;
        for k in pos + 1..perfs.len() {
            if distance(&perfs[k]) < distance(&perfs[next]) {
                next = k;
            }
        }
        perfs.swap(pos, next);
        head = ij(perfs[pos].cell);
        depth = perfs[pos].depth;
    }
}

impl Well {
    fn status(&mut self, status: &str) -> Result<(), String> {
        self.stop = status == "STOP";
        self.shut = !self.stop && shut(status)?;
        Ok(())
    }

    fn welopen(&mut self, r: &[&str], grid: &Grid) -> Result<(), String> {
        let status = field(r, 1, "OPEN");
        // Default selectors change the well, preserving individual states.
        // Explicit zero coordinates select *all* connections on Norne.
        if r.iter().skip(2).all(|s| s.is_empty()) {
            return self.status(status);
        }
        let closed = shut(status)?;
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
    /// Declared passive water species, including those not yet injected.
    pub fn tracer_names(&self) -> impl Iterator<Item = &str> {
        self.tracers.iter().map(String::as_str)
    }

    /// Whether the deck requests restart output at this report date.
    pub fn restart_requested(&self) -> bool {
        self.restart_requested
    }

    fn record(
        &mut self,
        key: &str,
        r: &[&str],
        grid: &Grid,
        order: &mut DeclarationOrder,
    ) -> Result<(), String> {
        if matches!(key, "GRUPTREE" | "GCONINJE" | "GCONPROD") {
            return self.groups.record(key, r);
        }
        let name = r[0];
        let well = self.wells.iter_mut().find(|w| w.name == name);
        if key == "WELSPECS" {
            if name.is_empty() || field(r, 9, "YES") != "YES" {
                return Err(format!("unsupported WELSPECS for {name:?}"));
            }
            // An explicit reference change reuses the original well slot.
            // Compare all other fields, ignoring trailing default markers.
            let datum = r
                .get(4)
                .filter(|s| !s.is_empty())
                .map(|s| num(s))
                .transpose()?;
            let mut spec: Vec<_> = r.iter().map(|s| s.to_string()).collect();
            if spec.len() > 4 {
                spec[4].clear();
            }
            while spec.last().is_some_and(String::is_empty) {
                spec.pop();
            }
            if let Some(w) = well {
                if datum.is_none() || order.specifications.get(name) != Some(&spec) {
                    return Err(format!(
                        "only explicit WELSPECS datum updates supported for {name}"
                    ));
                }
                w.datum = datum;
                return Ok(());
            }
            let head = [
                index(field(r, 2, ""), grid.dims[0])?,
                index(field(r, 3, ""), grid.dims[1])?,
            ];
            order.heads.insert(name.into(), head);
            order.specifications.insert(name.into(), spec);
            self.wells.push(Well {
                name: name.to_owned(),
                group: field(r, 1, "FIELD").to_owned(),
                datum,
                ..Default::default()
            });
            return Ok(());
        }
        let w = well.ok_or_else(|| format!("{key} before WELSPECS for {name}"))?;
        if key == "COMPORD" {
            match field(r, 1, "TRACK") {
                "INPUT" => order.input_order.insert(name.into()),
                "TRACK" => order.input_order.remove(name),
                mode => return Err(format!("unsupported COMPORD mode {mode} for {name}")),
            };
            return Ok(());
        }
        if key == "WELOPEN" {
            return w.welopen(r, grid);
        }
        if key == "WTEST" {
            w.test = Some(WellTest::parse(r)?);
            return Ok(());
        }
        if key == "WCONPROD" {
            return w.production(r);
        }
        if key == "WCONINJE" {
            w.status(field(r, 2, "OPEN"))?;
            w.control = match field(r, 1, "") {
                "GAS" => Control::GasRate,
                "WATER" | "WAT" => Control::WaterRate,
                phase => return Err(format!("unsupported WCONINJE phase {phase} for {name}")),
            };
            // A selected VFP table need not be evaluated unless THP is
            // actually used. Reject active THP constraints explicitly.
            if let Some(id) = r.get(8).filter(|s| !s.is_empty()) {
                let table = id
                    .parse::<usize>()
                    .map_err(|_| "invalid WCONINJE VFP table")?;
                if table != 0 && !self.injection_tables.contains(&table) {
                    return Err(format!("unknown VFPINJ table {id} for {name}"));
                }
            }
            w.group_rate = field(r, 3, "") == "GRUP";
            if !field(r, 5, "").is_empty()
                || !field(r, 7, "").is_empty()
                || r.iter().skip(9).any(|s| !s.is_empty())
            {
                return Err(format!("unsupported WCONINJE constraint for {name}"));
            }
            w.target = match field(r, 3, "") {
                "RATE" => num(field(r, 4, ""))?,
                "GRUP" if field(r, 4, "").is_empty() => 0.,
                _ => return Err(format!("expected WCONINJE RATE or GRUP for {name}")),
            };
            w.limit = num(field(r, 6, "6895"))?;
            if w.target < 0. || w.limit <= 0. {
                return Err(format!(
                    "expected nonnegative injection rate and positive BHP limit for {name}"
                ));
            }
            return Ok(());
        }
        if key == "WTRACER" {
            let species = field(r, 1, "");
            if !self.tracers.contains(species) || r.iter().skip(3).any(|s| !s.is_empty()) {
                return Err(format!(
                    "expected a declared water tracer and explicit WTRACER concentration for {name}"
                ));
            }
            let value = num(field(r, 2, ""))?;
            if value < 0. {
                return Err(format!("negative WTRACER concentration for {name}"));
            }
            if species == "SEA" {
                w.sea = value;
            } else {
                w.tracers.insert(species.to_owned(), value);
            }
            return Ok(());
        }
        if key == "WCONHIST" {
            // The historical BHP column is an observation. Rate-controlled
            // METRIC producers default to one atmosphere as a safety floor.
            w.limit = 1.01325;
            w.status(field(r, 1, "OPEN"))?;
            w.group_rate = false;
            w.observed = [
                num(field(r, 3, "0"))?,
                num(field(r, 4, "0"))?,
                num(field(r, 5, "0"))?,
            ];
            w.control = match field(r, 2, "") {
                "RESV" => Control::Voidage,
                "ORAT" if w.observed[0] == 0. => Control::Stopped,
                mode => return Err(format!("unsupported WCONHIST mode {mode} for {name}")),
            };
            if w.observed.iter().any(|&q| q < 0.) {
                return Err(format!("negative historical production for {name}"));
            }
            if w.control == Control::Stopped {
                // The non-controlling observed rates are historical data.
                // They must not generate a RESV target for a stopped well.
                w.observed = [0.; 3];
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
        order: &mut DeclarationOrder,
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
                        order,
                    )?;
                }
                // THP controls are rejected. Keep injection table IDs to
                // validate inactive VFP references on rate-controlled wells.
                "VFPPROD" | "VFPINJ" => {
                    let header = src.record()?;
                    if key == "VFPINJ" {
                        self.injection_tables.insert(
                            field(&header, 0, "")
                                .parse()
                                .map_err(|_| "invalid VFPINJ table ID")?,
                        );
                    }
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
                "WELSPECS" | "COMPDAT" | "COMPORD" | "WCONHIST" | "WCONINJE" | "WELOPEN"
                | "WCONPROD" | "GRUPTREE" | "GCONINJE" | "GCONPROD" | "WRFTPLT" | "WTRACER"
                | "WTEST" => loop {
                    let r = src.record()?;
                    if r.is_empty() {
                        break;
                    }
                    if key != "WRFTPLT" {
                        self.record(key, &r, grid, order)?;
                        if schedule.len() < order.stop {
                            order.record(key, &r);
                        }
                    }
                },
                "RPTRST" => {
                    self.restart_requested = match src.record()?.as_slice() {
                        ["0"] => false,
                        ["2"] => true,
                        _ => return Err("expected legacy RPTRST mode 0 or 2".into()),
                    };
                }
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
                        schedule.push(self.snapshot(grid, order)?);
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

    fn snapshot(&mut self, grid: &Grid, order: &DeclarationOrder) -> Result<Self, String> {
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
        result.wells.retain_mut(|w| {
            if w.shut {
                result.shut_wells.push(w.name.clone());
                return false;
            }
            if w.stop {
                // STOP leaves the perforations live. Edit only the current
                // snapshot, so a later WELOPEN restores the requested rate.
                w.target = 0.;
                w.observed = [0.; 3];
                if !w.injector() {
                    w.control = Control::Stopped;
                }
            }
            // Closed connections still define the path to an open leg.
            // Reorder the snapshot only. WELOPEN uses declaration ordinals.
            let [nx, ny, _] = grid.dims;
            if !order.input_order.contains(&w.name) {
                track(&mut w.perf, order.heads[&w.name], |cell| {
                    let global = grid.cells[cell].global;
                    [global % nx, global / nx % ny]
                });
            }
            w.perf.retain(|p| !p.shut);
            true
        });
        result.groups.allocate(&mut result.wells)?;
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
    read_with_order(path, reservoir, count, &mut DeclarationOrder::default())
}

pub(in crate::corner) fn read_with_order(
    path: impl AsRef<Path>,
    reservoir: &Reservoir,
    count: usize,
    order: &mut DeclarationOrder,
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
        tracers: reservoir.input.water_tracers()?,
        initial_dt: 1.,
        max_dt: 365.,
        growth: 3.,
        ..Default::default()
    };
    let mut schedule = Vec::new();
    interval.parse(
        path.as_ref(),
        &reservoir.grid,
        0,
        &mut schedule,
        count,
        order,
    )?;
    if schedule.is_empty() || (count != usize::MAX && schedule.len() != count) {
        return Err(format!(
            "requested {count} report dates, found {}",
            schedule.len()
        ));
    }
    Ok(schedule)
}

/// Parse the complete history, including all report dates in included files.
pub fn read_all_schedule(
    path: impl AsRef<Path>,
    reservoir: &Reservoir,
) -> Result<Vec<Interval>, String> {
    read_schedule(path, reservoir, usize::MAX)
}
