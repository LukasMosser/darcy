//! First history-control interval on a METRIC, live-oil/wet-gas grid.
//! The grid and Jacobian graph are fixed throughout the interval. A trial
//! substep cannot change accepted mass, hysteresis history or well heads.
use super::{
    properties::{primary, Properties},
    wells, Input, Reservoir,
};
use crate::{
    deck::num,
    fluid::{Hydrocarbon, Props, State},
    linear::{Block, System, V},
    model::{fluxes, normalize, update_cell, Face},
    Options, Stats,
};
use std::{
    collections::HashMap,
    path::Path,
    time::{Duration, Instant},
};

/// All phase vectors use oil, water, gas order in standard m³ or m³/day.
pub struct Step {
    pub day: f64,
    pub pressure: f64,
    pub rates: [f64; 3],
    pub produced: [f64; 3],
    pub inventory: [f64; 3],
    pub wells: Vec<WellReport>,
}
pub struct WellReport {
    pub name: String,
    pub bhp: f64,
    pub rates: [f64; 3],
}
pub struct Sample {
    pub global: usize,
    pub pressure: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
}
/// One-based logical completion coordinates, absolute flowing pressure
/// in bar, and signed surface rates ordered oil, water and gas.
pub struct Completion {
    pub well: String,
    pub ijk: [usize; 3],
    pub pressure: f64,
    pub rates: [f64; 3],
}

pub struct Solution {
    pub completions: Vec<Completion>,
    pub stats: Stats,
    pub steps: Vec<Step>,
    pub cells: Vec<Sample>,
    pub initial: [f64; 3],
    pub setup: Duration,
    pub simulation: Duration,
    pub linear: Duration,
    pub threshold_faces: usize,
}

fn thresholds(input: &Input) -> Result<HashMap<(usize, usize), f64>, String> {
    let mut map = HashMap::new();
    if let Some(rows) = input.keywords.get("THPRES") {
        for row in rows.iter().filter(|r| !r.is_empty()) {
            let [a, b, value] = row.as_slice() else {
                return Err("expected THPRES region pair and explicit pressure".into());
            };
            let region = |s: &str| {
                s.parse::<usize>()
                    .ok()
                    .filter(|&i| i > 0)
                    .ok_or("invalid THPRES region")
            };
            let (a, b) = (region(a)?, region(b)?);
            let p = num(value)?;
            if a == b || p < 0. || !p.is_finite() {
                return Err("invalid THPRES barrier".into());
            }
            if map
                .insert((a.min(b), a.max(b)), p)
                .is_some_and(|prev| prev != p)
            {
                return Err("conflicting THPRES entries for a region pair".into());
            }
        }
    }
    Ok(map)
}

fn system(r: &Reservoir, wells: &[wells::Well], gpu: bool) -> Result<(System, Vec<Face>), String> {
    let mut graph = vec![vec![]; r.grid.cells.len()];
    let mut faces = Vec::with_capacity(r.connections.len());
    let region = r.input.field("EQLNUM")?;
    let barriers = thresholds(&r.input)?;
    for e in &r.connections {
        let (i, j) = (r.grid.local[e.a], r.grid.local[e.b]);
        let (a, b) = (region[e.a] as usize, region[e.b] as usize);
        let dz = r.grid.cells[i].depth - r.grid.cells[j].depth;
        let threshold = barriers.get(&(a.min(b), a.max(b))).copied().unwrap_or(0.);
        graph[i].push(j);
        graph[j].push(i);
        faces.push(Face {
            i,
            j,
            ij: 0,
            ji: 0,
            trans: e.trans,
            gravity: dz * 0.5 * 9.80665e-5,
            threshold,
        });
    }
    // Eliminating a common well pressure couples every open completion.
    for w in wells {
        for i in w.cells() {
            graph[i].extend(w.cells());
        }
    }
    let mut sys = System::with_storage(graph, !gpu);
    if !gpu {
        sys.enable_pressure();
    }
    for f in &mut faces {
        f.ij = sys.index(f.i, f.j);
        f.ji = sys.index(f.j, f.i);
    }
    Ok((sys, faces))
}

struct Model {
    sys: System,
    faces: Vec<Face>,
    laws: Properties,
    pv: Vec<f64>,
    volume: f64,
    state: Vec<State>,
    props: Vec<Props>,
    wells: Vec<wells::Well>,
    stats: Stats,
    linear: Duration,
    #[cfg(feature = "cuda")]
    device: Option<crate::blackoil::linear::Solver>,
}

impl Model {
    fn average(&self) -> [f64; 3] {
        let mut sum = V::default();
        let mut weight = 0.;
        for (i, s) in self.state.iter().enumerate() {
            let w = self.pv[i] * (1. - s.sw) * self.laws.pv_mult(i, s.p);
            sum = sum + V([s.p, self.props[i].rs.0, self.props[i].rv.0]) * w;
            weight += w;
        }
        (sum * (1. / weight)).0
    }
    fn inventory(&self) -> V {
        self.props
            .iter()
            .zip(&self.pv)
            .fold(V::default(), |acc, (v, &pv)| {
                acc + V(v.mass.map(|m| m.0)) * pv
            })
    }

    fn assemble(&mut self, dt: f64, old: &[V]) -> Result<(f64, f64), String> {
        let sys = &mut self.sys;
        sys.a.fill(Block::default());
        for (i, v) in self.props.iter_mut().enumerate() {
            *v = self.laws.eval(i, self.state[i]);
            let scale = self.pv[i] / dt;
            sys.rhs[i] = (V(v.mass.map(|m| m.0)) - old[i]) * scale;
            sys.a[sys.diag[i]] = Block(v.mass.map(|m| m.1 * scale));
        }
        fluxes(&self.faces, &self.props, sys, true);
        for w in &mut self.wells {
            let first = w.cells().next().ok_or("well has no active connections")?;
            w.assemble(&self.props, self.laws.pvt(first), sys)?;
        }
        Ok(normalize(sys, &self.props, &self.pv, self.volume, dt, true))
    }
    fn solve(&mut self, tol: f64) -> Result<bool, String> {
        const LIMIT: usize = 100;
        #[cfg(feature = "cuda")]
        if let Some(device) = &mut self.device {
            let ok = device.solve(&mut self.sys, tol, LIMIT)?;
            self.stats.gpu_cpr = Some(device.stats);
            return Ok(ok);
        }
        Ok(self.sys.solve(tol, LIMIT).is_some())
    }
    fn step(&mut self, dt: f64, old: &[V], opt: &Options) -> Result<bool, String> {
        let mut last = f64::INFINITY;
        let mut damping: f64 = 1.;
        for it in 0..=12 {
            let (cnv, mb) = self.assemble(dt, old)?;
            if opt.verbose {
                eprintln!("dt {dt:.6} Newton {it} cnv {cnv:.3e} mb {mb:.3e}");
            }
            if cnv <= opt.cnv && mb <= opt.balance {
                self.stats.max_cnv = self.stats.max_cnv.max(cnv);
                self.stats.max_balance = self.stats.max_balance.max(mb);
                self.stats.accepted += 1;
                return Ok(true);
            }
            if !cnv.is_finite() || it == 12 {
                break;
            }
            if it > 2 && cnv > last * 1.1 {
                damping = (damping * 0.75).max(0.4);
            } else if cnv < last * 0.35 {
                damping = 1.;
            }
            last = cnv;
            self.stats.newton += 1;
            let start = Instant::now();
            let ok = self.solve(opt.linear_tolerance)?;
            self.linear += start.elapsed();
            self.stats.linear += self.sys.iterations;
            if opt.verbose {
                eprintln!("  BiCGSTAB {} success {ok}", self.sys.iterations);
            }
            if !ok {
                return Ok(false);
            }
            for (i, (s, &x)) in self.state.iter_mut().zip(&self.sys.x).enumerate() {
                update_cell(s, x, damping, true, true, |s| {
                    let so = (1. - s.sw - s.sg()).max(0.);
                    (self.laws.rs_sat(i, s.p, so), self.laws.rv_sat(i, s.p, so))
                });
                // With no hydrocarbon, neither solution ratio can serve as
                // an independent variable. Keep the gas saturation column.
                if s.sw >= 1. {
                    s.phase = Hydrocarbon::Both;
                    s.x = 0.;
                }
            }
        }
        Ok(false)
    }
    fn advance(&mut self, interval: &wells::Interval, opt: &Options) -> Result<Vec<Step>, String> {
        let mut dt = interval.initial_dt;
        let days = interval.days;
        let max_dt = opt.max_dt.min(interval.max_dt);
        let mut day = 0.;
        let mut reports = vec![];
        let mut produced = V::default();
        let initial = self.inventory();
        while day < days {
            dt = dt.min(max_dt).min(days - day);
            if day + dt <= day {
                return Err("timestep cannot advance time".into());
            }
            let old: Vec<_> = self.props.iter().map(|v| V(v.mass.map(|m| m.0))).collect();
            let [pressure, rs, rv] = self.average();
            if !pressure.is_finite() {
                return Err("empty hydrocarbon volume".into());
            }
            for w in &mut self.wells {
                let first = w.cells().next().ok_or("well has no active connections")?;
                w.prepare(&self.props, self.laws.pvt(first), pressure, rs, rv);
            }
            let previous = self.state.clone();
            let wells = self.wells.clone();
            while !self.step(dt, &old, opt)? {
                self.stats.rejected += 1;
                dt *= 0.5;
                if dt < 1e-4 || day + dt <= day {
                    return Err(format!("failed to converge at day {day}"));
                }
                self.state.copy_from_slice(&previous);
                self.wells.clone_from(&wells);
            }
            day += dt;
            for (i, &s) in self.state.iter().enumerate() {
                self.laws.accept(i, s);
            }
            let rates = self.wells.iter().fold(V::default(), |v, w| v + V(w.q));
            produced = produced + rates * dt;
            let inventory = self.inventory();
            let error = inventory + produced - initial;
            for k in 0..3 {
                self.stats.inventory_error[k] =
                    self.stats.inventory_error[k].max(error.0[k].abs() / initial.0[k].max(1.));
            }
            reports.push(Step {
                day,
                pressure: self.average()[0],
                rates: rates.0,
                produced: produced.0,
                inventory: inventory.0,
                wells: self
                    .wells
                    .iter()
                    .map(|w| WellReport {
                        name: w.name.clone(),
                        bhp: w.bhp,
                        rates: w.q,
                    })
                    .collect(),
            });
            dt *= interval.growth;
        }
        Ok(reports)
    }
}

/// Advance through the first DATES record only. GPU mode offloads every
/// Newton linear system to CUDA, including CPR-AMG setup and application.
pub fn first_interval(
    path: impl AsRef<Path>,
    opt: &Options,
    gpu: bool,
) -> Result<Solution, String> {
    let start = Instant::now();
    #[cfg(not(feature = "cuda"))]
    if gpu {
        return Err("GPU history requires --features cuda".into());
    }
    if !(opt.max_dt > 0.
        && opt.cnv.is_finite()
        && opt.cnv > 0.
        && opt.balance.is_finite()
        && opt.balance > 0.
        && (0.0..1.).contains(&opt.linear_tolerance)
        && opt.linear_tolerance > 0.)
    {
        return Err("invalid timestep or tolerance".into());
    }
    let path = path.as_ref();
    let r = Reservoir::read(path)?;
    let init = r.initialize()?;
    let mut interval = wells::read(path, &r)?;
    let laws = Properties::new(&r.input, &r.grid, &init, interval.vappars)?;
    let state: Vec<_> = init.iter().map(primary).collect();
    let props = state
        .iter()
        .enumerate()
        .map(|(i, &s)| laws.eval(i, s))
        .collect();
    let (sys, faces) = system(&r, &interval.wells, gpu)?;
    let threshold_faces = faces.iter().filter(|f| f.threshold > 0.).count();
    #[cfg(feature = "cuda")]
    let device = if gpu {
        Some(crate::blackoil::linear::Solver::new(&sys, &faces)?)
    } else {
        None
    };
    let pv: Vec<_> = r.grid.cells.iter().map(|c| c.pv).collect();
    let mut model = Model {
        sys,
        faces,
        laws,
        volume: pv.iter().sum(),
        pv,
        state,
        props,
        wells: std::mem::take(&mut interval.wells),
        stats: Stats {
            active: init.len(),
            ..Stats::default()
        },
        linear: Duration::ZERO,
        #[cfg(feature = "cuda")]
        device,
    };
    let initial = model.inventory().0;
    let setup = start.elapsed();
    let start = Instant::now();
    let steps = model.advance(&interval, opt)?;
    let simulation = start.elapsed();
    let cells = model
        .state
        .iter()
        .enumerate()
        .map(|(i, s)| Sample {
            global: r.grid.cells[i].global,
            pressure: s.p,
            sw: s.sw,
            sg: s.sg(),
            rs: model.props[i].rs.0,
            rv: model.props[i].rv.0,
        })
        .collect();
    let [nx, ny, _] = r.grid.dims;
    let mut completions = Vec::new();
    for w in &model.wells {
        for (i, pressure, rates) in w.perforations() {
            let g = r.grid.cells[i].global;
            completions.push(Completion {
                well: w.name.clone(),
                ijk: [g % nx + 1, g / nx % ny + 1, g / (nx * ny) + 1],
                pressure,
                rates,
            });
        }
    }
    Ok(Solution {
        completions,
        stats: model.stats,
        steps,
        cells,
        initial,
        setup,
        simulation,
        linear: model.linear,
        threshold_faces,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fluid::{c, D};

    #[test]
    fn threshold_is_symmetric_and_explicit() {
        let mut input = Input::default();
        let record = |r: &str| r.split_whitespace().map(String::from).collect();
        input.keywords.insert(
            "THPRES".into(),
            vec![record("1 3 0.5"), record("3 1 0.5"), vec![]],
        );
        assert_eq!(thresholds(&input).unwrap(), HashMap::from([((1, 3), 0.5)]));
        let rows = input.keywords.get_mut("THPRES").unwrap();
        rows[1] = record("3 1 0.2");
        assert!(thresholds(&input).is_err());
        input.keywords.get_mut("THPRES").unwrap()[1] = record("1 2 *");
        assert!(thresholds(&input).is_err());
    }

    #[test]
    fn threshold_cuts_phase_potential_and_jacobian() {
        let mut sys = System::new(vec![vec![1], vec![0]]);
        let face = Face {
            i: 0,
            j: 1,
            ij: 1,
            ji: 2,
            gravity: 0.001,
            trans: 2.,
            threshold: 1.,
        };
        let prop = |p, m| {
            let mut v = Props::default();
            v.pressure[0] = D(p, V([1., 0., 0.]));
            v.rho[0] = c(500.);
            v.mob[0] = c(m);
            v.rs = c(3.);
            v
        };
        // Gravity consumes 1 bar. The next bar is the inter-region barrier.
        for (p, q, dq) in [
            (10., 0., 0.),
            (11., 0., 0.),
            (12., 0., 0.),
            (13., 4., 4.),
            (9., -6., 6.),
        ] {
            sys.rhs.fill(V::default());
            sys.a.fill(Block::default());
            fluxes(
                std::slice::from_ref(&face),
                &[prop(p, 2.), prop(10., 3.)],
                &mut sys,
                true,
            );
            assert_eq!(sys.rhs[0].0, [q, 0., 3. * q]);
            assert_eq!(sys.rhs[1].0, [-q, 0., -3. * q]);
            for (a, sign) in sys.a.iter().zip([1., -1., -1., 1.]) {
                assert_eq!(a.0[0].0[0], sign * dq);
                assert_eq!(a.0[2].0[0], sign * dq * 3.);
            }
        }
    }
}
