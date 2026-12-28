//! METRIC, unformatted unified Eclipse restart exchange. The original deck
//! supplies PVT, controls, geometry, capillary scaling and completion topology.
//! External simulators and Darcy exchange ordinary solution and well vectors.
mod output;
mod records;
#[cfg(test)]
mod tests;

use super::{
    restart::Progress,
    wells::{DeclarationOrder, Interval, Well},
    HistoryOptions, Hydrocarbon, Input, Model, SeaReport, State, Tracer, V,
};
use crate::deck::calendar_day;
use records::Report;
use std::{
    collections::{BTreeMap, HashMap},
    path::Path,
};

// OPM 2024.10 VectorItems/well.hpp. One signed rate, one production
// total and one injection total array, in TRACER declaration order.
const TRACER: usize = 130;
const EPS: f64 = 4. * f32::EPSILON as f64;

pub(super) struct Exchange {
    source: Option<(Report, usize)>,
    pub from_solution: bool,
    dims: [usize; 3],
    start: f64,
    cells: Vec<i32>,
    names: Vec<String>,
    stride: usize,
    thresholds: Vec<f64>,
    pcow: Vec<f64>,
    order: DeclarationOrder,
    groups: usize,
    totals: BTreeMap<String, Vec<f64>>,
}

impl Exchange {
    pub fn new(
        deck: &Path,
        input: &Input,
        globals: &[usize],
        schedule: &[Interval],
        run: &HistoryOptions,
        order: DeclarationOrder,
        initial: Option<&[crate::corner::State]>,
    ) -> Result<Option<Self>, String> {
        let mut source = run.eclipse_restart.clone();
        if let Some(records) = input.keywords.get("RESTART") {
            if source.is_some()
                || records.len() != 1
                || records[0].len() != 2
                || records[0][0] == "*"
            {
                return Err(
                    "expected a single RESTART 'BASE' REPORT / or --eclipse-restart".into(),
                );
            }
            let base = &records[0][0];
            let name = if base.to_ascii_uppercase().ends_with(".UNRST") {
                base.clone()
            } else {
                format!("{base}.UNRST")
            };
            source = Some((
                deck.with_file_name(name),
                records[0][1]
                    .parse()
                    .map_err(|_| "invalid RESTART report")?,
            ));
        }
        if source.is_none() && run.unrst.is_none() {
            return Ok(None);
        }
        // The Eclipse exchange schema assumes wet gas, including RV
        // and a VAPOIL flag in LOGIHEAD. Native checkpoints support PVDG.
        if input.keywords.contains_key("PVDG") {
            return Err("PVDG history requires native checkpoints for restart, Eclipse exchange supports wet gas only".into());
        }
        if run.restart.is_some() {
            return Err("native restart cannot be combined with Eclipse restart exchange".into());
        }
        if let Some(path) = &run.unrst {
            if run.checkpoint.as_ref() == Some(path)
                || path.try_exists().map_err(|e| e.to_string())?
            {
                return Err(format!(
                    "Eclipse output {} needs a separate new file",
                    path.display()
                ));
            }
        }
        let stop = run.checkpoint_at.unwrap_or(schedule.len());
        if source.as_ref().is_some_and(|(_, n)| *n == 0 || *n >= stop) {
            return Err(
                "Eclipse restart report must be positive and precede the requested stop".into(),
            );
        }
        let names: Vec<_> = input
            .keywords
            .get("TRACER")
            .into_iter()
            .flatten()
            .filter_map(|row| row.first().cloned())
            .collect();
        if names.iter().any(|n| !n.is_ascii() || n.len() > 7) {
            return Err("Eclipse water tracer names must fit seven ASCII bytes".into());
        }
        let dimension = |k: &str, i: usize, default: usize| -> Result<usize, String> {
            match input
                .keywords
                .get(k)
                .and_then(|r| r.first())
                .and_then(|r| r.get(i))
                .map(String::as_str)
            {
                None | Some("*") => Ok(default),
                Some(v) => v.parse().map_err(|_| format!("invalid {k} dimension")),
            }
        };
        let stride = dimension("TRACERS", 1, names.len())?;
        let groups = dimension("WELLDIMS", 2, 0)?.max(order.groups.len());
        if stride < names.len() || stride > 1024 || groups > 65535 {
            return Err("unsupported TRACERS or WELLDIMS dimensions".into());
        }
        let start = calendar_day(
            &input.records("START")?[0]
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        )?;
        let mut thresholds = vec![];
        if input.keywords.contains_key("THPRES") {
            let n = dimension("EQLDIMS", 0, 1)?;
            if n > 2048 {
                return Err("too many threshold regions".into());
            }
            thresholds.resize(n * n, 0.);
            for ((a, b), p) in super::thresholds(input)? {
                if b > n {
                    return Err("THPRES outside EQLDIMS".into());
                }
                thresholds[(a - 1) * n + b - 1] = p;
                thresholds[(b - 1) * n + a - 1] = p;
            }
        }
        let source = match source {
            Some((path, n)) => {
                let rec = Report::read(&path, n, &names)
                    .map_err(|e| format!("invalid Eclipse restart {}: {e}", path.display()))?;
                Some((rec, n))
            }
            None => None,
        };
        let pcow = match initial {
            Some(initial) => initial.iter().map(|s| s.pcow_max).collect(),
            None => {
                let (rec, _) = source.as_ref().ok_or("need EQUIL or an Eclipse restart")?;
                if run.checkpoint.is_some() {
                    return Err("native checkpoints require the original EQUIL deck, use --unrst for a RESTART deck".into());
                }
                rec.floats("PPCW", globals.len())?.to_vec()
            }
        };
        Ok(Some(Self {
            source,
            from_solution: initial.is_none(),
            dims: input.dims,
            start,
            cells: globals.iter().map(|&g| g as i32 + 1).collect(),
            names,
            stride,
            thresholds,
            pcow,
            order,
            groups,
            totals: BTreeMap::new(),
        }))
    }

    pub fn initial_state(&self) -> Result<(Vec<State>, &[f64]), String> {
        let (rec, _) = self.source.as_ref().ok_or("missing Eclipse restart")?;
        Ok((self.decode_cells(rec)?, &self.pcow))
    }

    fn ijk(&self, cell: usize) -> [i32; 3] {
        let [nx, ny, _] = self.dims.map(|n| n as i32);
        let n = self.cells[cell] - 1;
        [n % nx + 1, n / nx % ny + 1, n / (nx * ny) + 1]
    }

    fn width(&self) -> usize {
        TRACER + 5 * self.stride + 2
    }

    pub fn accept(&mut self, wells: &[Well], sea: &SeaReport, dt: f64) {
        let width = self.width();
        for (j, well) in wells.iter().enumerate() {
            let x = self
                .totals
                .entry(well.name.clone())
                .or_insert_with(|| vec![0.; width]);
            let (index, sign) = if well.injector() { (22, -1.) } else { (18, 1.) };
            for (offset, q) in well.q.iter().enumerate() {
                x[index + offset] += sign * q * dt;
            }
            for (k, name) in self.names.iter().enumerate() {
                if let Some(t) = if name == "SEA" {
                    Some(sea)
                } else {
                    sea.others.get(name)
                } {
                    let out = well.q[1].max(0.) * t.well_concentrations[j];
                    let input = t.well_injection_rates[j];
                    x[TRACER + k] = out - input;
                    x[TRACER + self.stride + k] += out * dt;
                    x[TRACER + 2 * self.stride + k] += input * dt;
                }
            }
        }
    }

    pub fn restore(
        &mut self,
        p: &mut Progress,
        m: &mut Model,
        schedule: &[Interval],
    ) -> Result<(), String> {
        let Some((rec, n)) = self.source.take() else {
            return Ok(());
        };
        let step = &schedule[n - 1];
        let h = rec
            .ints
            .get("INTEHEAD")
            .filter(|v| v.len() >= 69)
            .ok_or("missing or short INTEHEAD")?;
        let days = rec
            .floats
            .get("DOUBHEAD")
            .and_then(|d| d.first())
            .ok_or("missing DOUBHEAD")?;
        if h[2] != 1 || h[14] != 7 {
            return Err("expected METRIC, three-phase Eclipse restart".into());
        }
        if h[8..11] != self.dims.map(|d| d as i32)
            || h[11] != m.state.len() as i32
            || rec.ints.get("DRCYACT").is_some_and(|v| *v != self.cells)
        {
            return Err("restart grid mismatch".into());
        }
        let date = output::date(self.start + step.days);
        if h[68] != n as i32 || (days - step.days).abs() > 1. / 86400. || h[64..67] != date[..3] {
            return Err("restart date or report does not match the schedule".into());
        }
        if !self.thresholds.is_empty() {
            let actual = rec.floats("THRESHPR", self.thresholds.len())?;
            if actual
                .iter()
                .zip(&self.thresholds)
                .any(|(a, b)| (a - b).abs() > EPS * b.abs().max(1.))
            {
                return Err("restart THRESHPR differs from deck".into());
            }
        }
        if let Some(v) = rec.floats.get("PPCW") {
            if v.len() != self.pcow.len()
                || v.iter()
                    .zip(&self.pcow)
                    .any(|(a, b)| (a - b).abs() > EPS * b.abs().max(1.))
            {
                return Err("restart PPCW differs from initial capillary scaling".into());
            }
        }
        p.completed = n;
        p.day = step.days;
        self.restore_cells(m, &rec)?;
        m.wells.clone_from(&step.wells);
        self.restore_wells(&mut m.wells, &rec, h, step)?;
        let groups = size(h[20])?;
        let group_width = size(h[38])?;
        if groups > 0 && group_width >= 17 && rec.floats.contains_key("XGRP") {
            let field = &rec.floats("XGRP", groups * group_width)?[(groups - 1) * group_width..];
            p.produced = V([field[10], field[11], field[12]]);
            p.injected = V([field[14], field[15], field[16]]);
        } else {
            for x in self.totals.values() {
                p.produced = p.produced + V([x[18], x[19], x[20]]);
                p.injected = p.injected + V([x[22], x[23], x[24]]);
            }
        }
        if self.from_solution {
            // No independent initial state was supplied. Reconstruct the
            // inventory basis from the opening solution and surface ledger.
            p.initial = m.inventory() + p.produced - p.injected;
            if p.initial.0.iter().any(|v| !v.is_finite() || *v < 0.) {
                return Err("invalid inventory reconstructed from Eclipse restart".into());
            }
        }
        self.restore_tracers(m, &rec)?;
        if rec.floats.contains_key("DRCYCTRL") {
            let data = rec.floats("DRCYCTRL", 3 + m.wells.len() + self.names.len())?;
            if data[0] <= 0. || data[1] < 0. || data[2] < 0. {
                return Err("invalid Eclipse timestep feedback".into());
            }
            p.proposal = Some(data[0]);
            p.plume.dt = (data[1] > 0.).then_some(data[1]);
            p.plume.concentration = data[2];
            for (w, &c) in m.wells.iter().zip(&data[3..]) {
                if c >= 0. {
                    p.plume.flowing.insert(w.name.clone(), c);
                } else if c != -1. {
                    return Err("invalid Eclipse tracer feedback".into());
                }
            }
            for (name, &loss) in self.names.iter().zip(&data[3 + m.wells.len()..]) {
                let t = if name == "SEA" {
                    Some(&mut m.tracer)
                } else {
                    m.tracer.others.get_mut(name)
                };
                if loss < 0. || (loss != 0. && t.is_none()) {
                    return Err("invalid crossflow loss".into());
                }
                if let Some(t) = t {
                    t.crossflow_loss = loss;
                    t.opening_balance += loss;
                }
            }
        }
        Ok(())
    }

    fn decode_cells(&self, r: &Report) -> Result<Vec<State>, String> {
        let n = self.cells.len();
        let mut state = Vec::with_capacity(n);
        let get = |k| r.floats(k, n);
        let (p, w, g, rs, rv) = (
            get("PRESSURE")?,
            get("SWAT")?,
            get("SGAS")?,
            get("RS")?,
            get("RV")?,
        );
        let phases = r
            .ints
            .contains_key("DRCYPHAS")
            .then(|| r.ints("DRCYPHAS", n))
            .transpose()?;
        for i in 0..n {
            if p[i] <= 0.
                || w[i] + g[i] > 1. + EPS
                || rs[i] < 0.
                || rv[i] < 0.
                || [w[i], g[i]].iter().any(|v| !(-EPS..=1. + EPS).contains(v))
            {
                return Err(format!(
                    "out-of-range Eclipse state in global cell {}",
                    self.cells[i]
                ));
            }
            // OPM may write tiny negative gas saturation or round a gas-only
            // state across the unit simplex when exporting binary32 arrays.
            let sw = w[i].clamp(0., 1.);
            let sg = g[i].clamp(0., 1. - sw);
            let (phase, x) = if let Some(phase) = phases {
                match phase[i] {
                    0 => (Hydrocarbon::Both, sg),
                    1 if sg == 0. => (Hydrocarbon::Oil, rs[i]),
                    2 if 1. - sw - sg <= EPS => (Hydrocarbon::Gas, rv[i]),
                    _ => return Err("inconsistent Eclipse phase flag".into()),
                }
            } else if sw == 1. {
                (Hydrocarbon::Both, 0.)
            } else if sg == 0. {
                (Hydrocarbon::Oil, rs[i])
            } else if 1. - sw - sg <= EPS {
                (Hydrocarbon::Gas, rv[i])
            } else {
                (Hydrocarbon::Both, sg)
            };
            state.push(State {
                p: p[i],
                sw,
                x,
                phase,
            });
        }
        Ok(state)
    }

    fn restore_cells(&self, m: &mut Model, r: &Report) -> Result<(), String> {
        if !self.from_solution {
            m.state = self.decode_cells(r)?;
        }
        let n = m.state.len();
        let (oil_max, gas_max) = (r.floats("SOMAX", n)?, r.floats("SGMAX", n)?);
        for (i, &state) in m.state.iter().enumerate() {
            if [oil_max[i], gas_max[i]]
                .iter()
                .any(|v| !(-EPS..=1. + EPS).contains(v))
            {
                return Err(format!(
                    "out-of-range Eclipse saturation history in global cell {}",
                    self.cells[i]
                ));
            }
            let sw = state.sw;
            let sg = state.sg();
            // Flow can export lagged extrema. Include the accepted solution
            // when reconstructing Darcy's scanning curve.
            m.laws.restore_extrema(
                i,
                [
                    oil_max[i].clamp((1. - sw - sg).max(0.), 1.),
                    gas_max[i].clamp(sg, 1.),
                ],
            );
            m.props[i] = m.laws.eval(i, state);
            if m.props[i].mass.iter().any(|v| !v.0.is_finite()) {
                return Err("nonfinite Eclipse inventory".into());
            }
        }
        Ok(())
    }

    fn restore_wells(
        &mut self,
        wells: &mut [Well],
        r: &Report,
        h: &[i32],
        step: &Interval,
    ) -> Result<(), String> {
        let count = size(h[16])?;
        let capacity = size(h[17])?;
        let (wi, wx, wz) = (size(h[24])?, size(h[26])?, size(h[27])?);
        let (ci, cx) = (size(h[32])?, size(h[34])?);
        if count != step.wells.len() + step.shut_wells.len()
            || wi < 5
            || wx < 25
            || wz == 0
            || ci < 6
            || cx < 35
            || (!self.names.is_empty() && wx < TRACER + 2 * self.stride + self.names.len())
        {
            return Err("unsupported Eclipse well or completion layout".into());
        }
        if count == 0 {
            return Ok(());
        }
        let names = r
            .names
            .get("ZWEL")
            .filter(|v| v.len() == count * wz)
            .ok_or("missing or incomplete ZWEL")?;
        let iw = r.ints("IWEL", count * wi)?;
        let xw = r.floats("XWEL", count * wx)?;
        let ic = r.ints("ICON", count * capacity * ci)?;
        let xc = r.floats("XCON", count * capacity * cx)?;
        for j in 0..count {
            let name = &names[j * wz];
            let x = &xw[j * wx..(j + 1) * wx];
            let mut totals = vec![0.; self.width()];
            totals[18..25].copy_from_slice(&x[18..25]);
            for k in 0..self.names.len() {
                for offset in [TRACER + self.stride + k, TRACER + 2 * self.stride + k] {
                    totals[offset] = x[offset];
                }
            }
            if self.totals.insert(name.clone(), totals).is_some() {
                return Err("duplicate restart well".into());
            }
            if step.shut_wells.contains(name) {
                continue;
            }
            let well = wells
                .iter_mut()
                .find(|w| &w.name == name)
                .ok_or_else(|| format!("unexpected restart well {name}"))?;
            well.bhp = x[6];
            well.q = [x[0], x[1], x[2]];
            let count = size(iw[j * wi + 4])?;
            if count > capacity || well.bhp < 0. {
                return Err(format!("invalid restart well {name}"));
            }
            let mut perf = HashMap::new();
            for k in j * capacity..j * capacity + count {
                let a = &ic[k * ci..];
                if a[5] > 0 && perf.insert([a[1], a[2], a[3]], &xc[k * cx..]).is_some() {
                    return Err(format!("ambiguous completion on {name}"));
                }
            }
            let cells: Vec<_> = well.cells().map(|i| self.ijk(i)).collect();
            for (cell, connection) in cells.into_iter().zip(&mut well.perf) {
                let q = perf
                    .remove(&cell)
                    .ok_or_else(|| format!("missing {name} completion {cell:?}"))?;
                connection.q = [q[0], q[1], q[2]];
                connection.head = q[34] - well.bhp;
            }
            if !perf.is_empty() {
                return Err(format!("unexpected completion on {name}"));
            }
        }
        Ok(())
    }

    fn restore_tracers(&self, m: &mut Model, r: &Report) -> Result<(), String> {
        for (k, name) in self.names.iter().enumerate() {
            let mut t = Tracer::new(m.state.len());
            for x in self.totals.values() {
                t.produced += x[TRACER + self.stride + k];
                t.injected += x[TRACER + 2 * self.stride + k];
            }
            let c = r.floats(&format!("{name}F"), m.state.len())?;
            if c.iter().any(|&v| v < 0.) || t.produced < 0. || t.injected < 0. {
                return Err(format!("invalid tracer state for {name}"));
            }
            t.concentration.copy_from_slice(c);
            for (i, mass) in t.mass.iter_mut().enumerate() {
                *mass = c[i] * m.pv[i] * m.props[i].mass[1].0;
            }
            t.opening_balance = t.mass.iter().sum::<f64>() + t.produced - t.injected;
            if !t.opening_balance.is_finite() {
                return Err(format!("nonfinite opening balance for {name}"));
            }
            if name == "SEA" {
                t.flow_tracers = m.tracer.flow_tracers;
                t.others = std::mem::take(&mut m.tracer.others);
                m.tracer = t;
            } else if t.injected > 0. || t.produced > 0. || t.opening_balance != 0. {
                m.tracer.others.insert(name.clone(), t);
            }
        }
        Ok(())
    }
}

fn size(x: i32) -> Result<usize, String> {
    if !(0..=1_000_000).contains(&x) {
        return Err("invalid Eclipse header dimension".into());
    }
    Ok(x as usize)
}
