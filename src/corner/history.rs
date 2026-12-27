//! History controls on a METRIC, live-oil grid. The Jacobian
//! graph includes the union of scheduled well connections. A trial
//! substep cannot change accepted mass, hysteresis history or well heads.
use super::tracer::audit::Audit;
pub use super::tracer::{audit::AuditReport, SeaReport};
use super::{
    properties::{primary, undersaturated_oil, Properties},
    tracer::Tracer,
    wells, Input, Reservoir,
};
use crate::{
    deck::num,
    fluid::{c, Hydrocarbon, Props, State},
    linear::{Block, System, V},
    model::{fluxes, normalize, update_cell, Face},
    Options, Stats,
};
use std::{
    collections::HashMap,
    path::{Path, PathBuf},
    time::{Duration, Instant},
};
mod eclipse;
mod restart;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Backend {
    #[default]
    Cpu,
    /// Apple Metal block products with CPU preconditioning and true residual checks.
    Metal,
    /// Only the coupled linear solve runs on the GPU.
    GpuLinear,
    /// GPU assembly and solve, host primary variable updates.
    GpuAssembly,
    /// Reference configuration with host well constraints and damping.
    GpuHostWells,
    /// CUDA black oil with host passive tracer transport.
    GpuHostTracer,
    /// GPU reservoir and well equations, damping, corrections and phase switching.
    Gpu,
    /// Also check every GPU residual and matrix block against Rust.
    GpuVerify,
}

#[derive(Clone, Debug)]
pub struct HistoryOptions {
    /// Stop at this one-based DATES entry, or usize::MAX for the entire deck.
    pub intervals: usize,
    /// Resume after a previous accepted report. The DATES index stays absolute.
    pub restart: Option<PathBuf>,
    /// Resume from a positive report number in an unformatted unified Eclipse file.
    pub eclipse_restart: Option<(PathBuf, usize)>,
    /// Write the last accepted report in unformatted unified Eclipse format.
    pub unrst: Option<PathBuf>,
    /// Write the final accepted state to this native METRIC checkpoint.
    pub checkpoint: Option<PathBuf>,
    /// Optionally stop early, retaining the matrix graph for the full schedule.
    pub checkpoint_at: Option<usize>,
    /// Also refresh the checkpoint every N report dates.
    pub checkpoint_every: Option<usize>,
    pub backend: Backend,
    /// Retain cell samples at each schedule date for accuracy studies.
    pub snapshots: bool,
    /// In addition to reports retain snapshots at every supplied comparison endpoint.
    pub endpoint_snapshots: bool,
    /// Include completion pressures and rates at every retained step.
    pub completion_history: bool,
    /// Keep only report rows. Solver work counters still cover every step.
    pub reports_only: bool,
    /// Optional ordered substep end times, including every schedule date.
    pub endpoints: Vec<f64>,
    /// For comparisons, restart at the deck's initial dt after every date.
    pub legacy_steps: bool,
    /// Reproduce Newton-only timestep selection without transport feedback.
    pub newton_only: bool,
    /// Previous field-average tracer feedback, for controlled comparisons.
    pub field_tracer: bool,
    /// Upper bound in days while tracking a mobile SEA plume.
    pub tracer_max_dt: f64,
    /// Apply scheduled tracer concentrations to gross connection inflows.
    pub flow_tracers: bool,
    /// Independently audit one passive tracer with the serial Flow linear tolerance.
    pub audit_tracer: Option<String>,
    /// Relative residual threshold for the independent tracer audit only.
    pub audit_tolerance: Option<f64>,
    /// On CPU or Metal, retry a failed replay step by continuation in dt.
    pub endpoint_continuation: bool,
    /// Refine the first report interval after a flowing injector stops.
    /// Uses the tracer timestep cap there and Newton feedback elsewhere.
    pub event_steps: bool,
}

impl HistoryOptions {
    /// Default to the Flow 2024.10 serial solve setting.
    pub fn audit_reduction_target(&self) -> f64 {
        self.audit_tolerance.unwrap_or(1e-2)
    }
}

impl Default for HistoryOptions {
    fn default() -> Self {
        Self {
            intervals: 1,
            restart: None,
            eclipse_restart: None,
            unrst: None,
            checkpoint: None,
            checkpoint_at: None,
            checkpoint_every: None,
            backend: Backend::Cpu,
            snapshots: false,
            endpoint_snapshots: false,
            completion_history: false,
            reports_only: false,
            endpoints: vec![],
            legacy_steps: false,
            newton_only: false,
            field_tracer: false,
            tracer_max_dt: 0.25,
            flow_tracers: false,
            audit_tracer: None,
            audit_tolerance: None,
            endpoint_continuation: false,
            event_steps: false,
        }
    }
}

/// All phase vectors use oil, water, gas order in standard m³ or m³/day.
pub struct Step {
    pub completions: Option<Vec<Completion>>,
    pub sea: SeaReport,
    pub audit: Option<AuditReport>,
    pub day: f64,
    pub report: bool,
    pub pressure: f64,
    pub rates: [f64; 3],
    pub produced: [f64; 3],
    pub injection: [f64; 3],
    pub injected: [f64; 3],
    pub inventory: [f64; 3],
    pub wells: Vec<WellReport>,
    pub shut_wells: Vec<String>,
}
pub struct WellReport {
    pub name: String,
    pub bhp: f64,
    pub injector: bool,
    pub water_injector: bool,
    pub sea_concentration: f64,
    pub rates: [f64; 3],
}
pub struct Sample {
    pub sea: f64,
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
    pub snapshots: Vec<(f64, Vec<Sample>)>,
    pub assembly: Duration,
    pub update: Duration,
    pub assemblies: usize,
    pub gpu_assemblies: usize,
    pub gpu_updates: usize,
    pub gpu_well_solves: usize,
    pub gpu_tracer_steps: usize,
    pub max_tracer_difference: f64,
    pub gpu_damping_updates: usize,
    pub max_well_difference: f64,
    pub transport: Duration,
    pub max_update_difference: f64,
    pub max_matrix_difference: f64,
    pub max_residual_difference: f64,
    pub stats: Stats,
    pub steps: Vec<Step>,
    pub cells: Vec<Sample>,
    pub initial: [f64; 3],
    /// The material-balance basis came from a restart ledger without EQUIL.
    pub reconstructed_initial: bool,
    pub setup: Duration,
    pub simulation: Duration,
    pub linear: Duration,
    pub threshold_faces: usize,
    pub metal_products: usize,
    pub metal_retries: usize,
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

// Resolve unspecified THPRES at equilibrium, before the first Newton
// iterate. Only the upstream phase must be mobile. Preserve explicit values.
fn set_default_thresholds(r: &mut Reservoir, props: &[Props]) -> Result<(), String> {
    let Some(rows) = r.input.keywords.get("THPRES") else {
        return Ok(());
    };
    let mut missing = Vec::new();
    let mut maxima = HashMap::new();
    for (id, row) in rows.iter().enumerate() {
        if row.len() == 2 || (row.len() == 3 && row[2] == "*") {
            let a = row[0]
                .parse::<usize>()
                .map_err(|_| "invalid THPRES region")?;
            let b = row[1]
                .parse::<usize>()
                .map_err(|_| "invalid THPRES region")?;
            let key = (a.min(b), a.max(b));
            missing.push((id, key));
            maxima.insert(key, 0.0_f64);
        }
    }
    if missing.is_empty() {
        return Ok(());
    }
    let region = r.input.field("EQLNUM")?;
    for e in &r.connections {
        let (a, b) = (region[e.a] as usize, region[e.b] as usize);
        let Some(m) = maxima.get_mut(&(a.min(b), a.max(b))) else {
            continue;
        };
        let (i, j) = (r.grid.local[e.a], r.grid.local[e.b]);
        let g = (r.grid.cells[i].depth - r.grid.cells[j].depth) * 0.5 * 9.80665e-5;
        for k in 0..3 {
            let dp = (props[i].pressure[k].0 - props[j].pressure[k].0)
                - (props[i].rho[k].0 + props[j].rho[k].0) * g;
            let up = if dp > 0. { i } else { j };
            if props[up].mob[k].0 > 0. {
                *m = m.max(dp.abs());
            }
        }
    }
    let rows = r.input.keywords.get_mut("THPRES").unwrap();
    for (id, key) in missing {
        rows[id].truncate(2);
        rows[id].push(maxima[&key].to_string());
    }
    Ok(())
}

fn system(
    r: Reservoir,
    schedule: &[wells::Interval],
    gpu: bool,
) -> Result<(System, Vec<Face>), String> {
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
    // The faces now own all connection data needed by either backend.
    // Release the logical arrays and corner geometry before allocating
    // the matrix, AMG hierarchy and CUDA context.
    drop(r);
    // Eliminating a common well pressure couples every open completion.
    for w in schedule.iter().flat_map(|s| &s.wells) {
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

// A reservoir Newton correction can put a pressure-limited well on a
// nonphysical trial state with no bracketed rate. Only this failure is
// recoverable. Backend, input and verification errors remain fatal.
enum AssemblyError {
    Well(String),
    Fatal(String),
}

impl AssemblyError {
    fn retry(self, correction: usize, verbose: bool) -> Result<(), String> {
        // At iteration zero the well sees the accepted reservoir state.
        // A smaller dt cannot change its initial constraint.
        match self {
            Self::Well(message) if correction > 0 => {
                if verbose {
                    eprintln!("Newton {correction} rejecting well trial: {message}");
                }
                Ok(())
            }
            Self::Well(message) | Self::Fatal(message) => Err(message),
        }
    }
}

impl From<String> for AssemblyError {
    fn from(error: String) -> Self {
        Self::Fatal(error)
    }
}

struct Model {
    tracer: Tracer,
    transport: Duration,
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
    assembly: Duration,
    update: Duration,
    assemblies: usize,
    #[cfg(feature = "cuda")]
    device: Option<crate::blackoil::linear::Solver>,
}

fn host_update(laws: &Properties, state: &mut [State], corrections: &[V], damping: f64, old: &[V]) {
    for (i, (s, &x)) in state.iter_mut().zip(corrections).enumerate() {
        update_primary(laws, i, s, x, damping, old[i]);
    }
}

pub(super) fn update_primary(
    laws: &Properties,
    i: usize,
    s: &mut State,
    x: V,
    damping: f64,
    old: V,
) {
    let was = s.phase;
    let f = laws.pvt(i);
    let mut seed = None;
    update_cell(s, x, damping, true, f.wet(), |s| {
        let so = (1. - s.sw - s.sg()).max(0.);
        let rs = laws.rs_sat(i, s.p, so);
        // In a dry-gas system oil carries all dissolved gas. Preserve the
        // trial gas/oil component ratio before switch_phase discards a
        // negative Sg. The common pore-volume factor cancels. Resetting Rs
        // to saturation can cycle when oil first invades a water-only cell.
        if !f.wet() && was == Hydrocarbon::Both && s.x < 0. && s.sw < 1. {
            let p = c(s.p);
            let oil = so * undersaturated_oil(f, p, c(rs))[0].0;
            let gas = s.x * f.gas_pvt(p, c(0.))[0].0;
            seed = Some((rs + gas / oil).max(0.));
        }
        (rs, laws.rv_sat(i, s.p, so))
    });
    // Wet gas can also carry vaporized oil. Retain its accepted ratio seed.
    if let Some(rs) = seed {
        s.x = rs;
    } else if was == Hydrocarbon::Both && s.phase == Hydrocarbon::Oil && old.0[0] > 0. {
        s.x = s.x.min(old.0[2] / old.0[0]);
    }
    // With no hydrocarbon, neither solution ratio can serve as
    // an independent variable. Keep the gas saturation column.
    if s.sw >= 1. {
        s.phase = Hydrocarbon::Both;
        s.x = 0.;
    }
}

/// Keep the unconstrained proposal across report boundaries. A one-day
/// shut-in should not force the next long interval to start at one day.
/// When the maximum step binds, distribute the remainder evenly so the
/// final substep does not collapse to a sliver.
fn choose_dt(proposal: f64, cap: f64, remaining: f64) -> f64 {
    if proposal >= cap && remaining > cap {
        return (remaining / (remaining / cap).ceil()).min(cap);
    }
    let dt = proposal.min(cap);
    if remaining > dt && remaining < 1.5 * dt {
        remaining / 2.
    } else {
        remaining.min(dt)
    }
}

/// The nonlinear solver allows 18 corrections. Slow progress reduces
/// the next step even after convergence. Do not grow immediately after
/// a cutback or let a clipped report step shrink a healthy proposal.
fn next_dt(proposal: f64, dt: f64, iterations: usize, cut: bool, growth: f64) -> f64 {
    let factor = match iterations {
        0..=7 => growth,
        8..=9 => growth.min(1.5),
        10..=12 => 0.8,
        _ => 0.5,
    };
    if cut {
        dt * factor.min(1.)
    } else if factor < 1. {
        dt * factor
    } else {
        proposal.max(dt * factor)
    }
}

/// An independent bound for the next coupled step, based on accepted
/// tracer changes. A tiny producer concentration can change by orders
/// of magnitude while the injector cell is already nearly saturated.
/// Limit both the motion of the front and growth of this leading tail.
#[derive(Default)]
struct Breakthrough {
    dt: Option<f64>,
    concentration: f64,
    flowing: HashMap<String, f64>,
}

impl Breakthrough {
    fn bound(&self, cap: f64, injecting: bool) -> f64 {
        match self.dt {
            Some(dt) => dt.min(cap),
            None if injecting => cap.min(0.5),
            None => f64::INFINITY,
        }
    }

    /// Track each producing well independently. Summing the surface streams
    /// can hide a dilute arrival at one producer behind a mature plume at
    /// another. A well coming back on line starts a fresh pair of samples.
    fn well_change<'a>(&mut self, samples: impl Iterator<Item = (&'a str, f64)>) -> f64 {
        let mut current = HashMap::with_capacity(self.flowing.len());
        let mut change: f64 = 0.;
        for (name, c) in samples {
            if let Some((key, previous)) = self.flowing.remove_entry(name) {
                change = change.max(((c + 1e-12) / (previous + 1e-12)).ln().abs());
                current.insert(key, c);
            } else {
                current.insert(name.to_owned(), c);
            }
        }
        self.flowing = current;
        change
    }

    fn accept(&mut self, dt: f64, sea: &SeaReport, water: f64, cap: f64) {
        if sea.injected == 0. {
            return;
        }
        // Changes below 1 ppt carry little information. While shut in,
        // preserve the last flowing concentration instead of treating a
        // missing sample as a sudden fall to zero.
        let mut change = sea.max_change / 0.04;
        if water > 1e-10 {
            let c = sea.production_rate / water;
            let growth = ((c + 1e-12) / (self.concentration + 1e-12)).ln().abs();
            change = change.max(growth / 0.12);
            self.concentration = c;
        }
        self.adjust(dt, cap, change);
    }

    fn accept_wells(&mut self, dt: f64, sea: &SeaReport, wells: &[wells::Well], cap: f64) {
        if sea.injected == 0. {
            return;
        }
        let change = self.well_change(
            wells
                .iter()
                .zip(&sea.well_concentrations)
                .filter(|(w, _)| !w.injector() && w.q[1] > 1e-10)
                .map(|(w, &c)| (w.name.as_str(), c)),
        );
        // Absolute change bounds near the injector and log concentration
        // bounds at the producing wells measure different parts of the front.
        self.adjust(dt, cap, (sea.max_change / 0.06).max(change / 0.16));
    }

    fn adjust(&mut self, dt: f64, cap: f64, change: f64) {
        // Dampen the feedback and bound growth. A clipped final step
        // should not erase the proposal when both indicators are small.
        let factor = (1. / change.max(1e-12)).sqrt().clamp(0.5, 1.5);
        let next = if factor > 1. {
            (dt * factor).max(self.dt.unwrap_or_default())
        } else {
            dt * factor
        };
        self.dt = Some(next.max(0.125).min(cap));
    }
}

impl Model {
    /// Reuse the accepted component masses for the next Newton solve.
    /// Only refresh on acceptance, never on an attempted step or a retry.
    fn accepted_totals(&self, old: &mut [V]) -> (V, [f64; 3]) {
        let mut sum = V::default();
        let mut inventory = V::default();
        let mut weight = 0.;
        for (i, (s, mass)) in self.state.iter().zip(old).enumerate() {
            let w = self.pv[i] * (1. - s.sw) * self.laws.pv_mult(i, s.p);
            sum = sum + V([s.p, self.props[i].rs.0, self.props[i].rv.0]) * w;
            weight += w;
            *mass = V(self.props[i].mass.map(|m| m.0));
            inventory = inventory + *mass * self.pv[i];
        }
        (inventory, (sum * (1. / weight)).0)
    }
    fn inventory(&self) -> V {
        self.props
            .iter()
            .zip(&self.pv)
            .fold(V::default(), |acc, (v, &pv)| {
                acc + V(v.mass.map(|m| m.0)) * pv
            })
    }

    #[cfg(feature = "cuda")]
    fn completion_props(&mut self) {
        for i in self.wells.iter().flat_map(|w| w.cells()) {
            self.props[i] = self.laws.eval(i, self.state[i]);
        }
    }

    fn assemble(&mut self, dt: f64, old: &[V]) -> Result<(f64, f64), AssemblyError> {
        #[cfg(feature = "cuda")]
        if let Some(metric) = self.device.as_ref().and_then(|d| d.metric.as_ref()) {
            let audit = metric.verifying();
            if !metric.device_wells {
                metric.clear(&mut self.sys);
                self.completion_props();
                self.add_wells()?;
            }
            let norms =
                self.device
                    .as_mut()
                    .unwrap()
                    .assemble(&self.sys, &self.state, dt, self.volume)?;
            if audit {
                // The independent host well solve starts at the same accepted
                // heads. Continue from the device result after each check.
                self.host_system(dt, old)?;
                let device = self.device.as_mut().unwrap();
                device.read_wells(&mut self.wells, true)?;
                device.verify(&self.sys, dt, &self.pv)?;
            }
            return Ok(norms);
        }
        self.host_system(dt, old)
    }

    fn add_wells(&mut self) -> Result<(), AssemblyError> {
        for w in &mut self.wells {
            let first = w
                .cells()
                .next()
                .ok_or_else(|| "well has no active connections".to_owned())?;
            w.assemble(&self.props, self.laws.pvt(first), &mut self.sys)
                .map_err(AssemblyError::Well)?;
        }
        Ok(())
    }

    fn host_system(&mut self, dt: f64, old: &[V]) -> Result<(f64, f64), AssemblyError> {
        let sys = &mut self.sys;
        sys.a.fill(Block::default());
        for (i, v) in self.props.iter_mut().enumerate() {
            *v = self.laws.eval(i, self.state[i]);
            let scale = self.pv[i] / dt;
            sys.rhs[i] = (V(v.mass.map(|m| m.0)) - old[i]) * scale;
            sys.a[sys.diag[i]] = Block(v.mass.map(|m| m.1 * scale));
        }
        fluxes::<true>(&self.faces, &self.props, sys, true);
        self.add_wells()?;
        Ok(normalize(
            &mut self.sys,
            &self.props,
            &self.pv,
            self.volume,
            dt,
            true,
        ))
    }
    fn solve(&mut self, tol: f64) -> Result<bool, String> {
        const LIMIT: usize = 100;
        #[cfg(feature = "cuda")]
        if let Some(device) = &mut self.device {
            let ok = device.solve(&mut self.sys, tol, LIMIT)?;
            self.stats.gpu_cpr = Some(device.stats);
            return Ok(ok);
        }
        let ok = self.sys.solve(tol, LIMIT).is_some();
        #[cfg(all(feature = "metal", target_os = "macos"))]
        if self.sys.metal.as_ref().is_some_and(|m| m.failed) {
            return Err("Metal product failed".into());
        }
        Ok(ok)
    }
    fn step(
        &mut self,
        target: f64,
        old: &[V],
        opt: &Options,
        predict: bool,
    ) -> Result<bool, String> {
        #[cfg(feature = "cuda")]
        let host_damping = if let Some(device) = &mut self.device {
            device.start_attempt(&self.wells)?;
            device
                .metric
                .as_ref()
                .is_none_or(|m| !m.device_wells || m.verifying())
        } else {
            true
        };
        #[cfg(not(feature = "cuda"))]
        let host_damping = true;
        let mut last = f64::INFINITY;
        let mut previous = f64::INFINITY;
        let mut damping: f64 = 1.;
        // In continuation every intermediate equation uses the same
        // accepted accumulation. Advance neither time nor tracer until
        // the original target equation has converged.
        let mut dt = if predict { target / 8. } else { target };
        let max_newton = if predict { 96 } else { 18 };
        for it in 0..=max_newton {
            let start = Instant::now();
            let norms = self.assemble(dt, old);
            self.assembly += start.elapsed();
            self.assemblies += 1;
            let (cnv, mb) = match norms {
                Ok(values) => values,
                Err(failure) => {
                    failure.retry(it, opt.verbose)?;
                    break;
                }
            };
            if opt.verbose {
                eprintln!("dt {dt:.6} Newton {it} cnv {cnv:.3e} mb {mb:.3e}");
            }
            if cnv <= opt.cnv && mb <= opt.balance {
                if dt < target {
                    // Limit the final jump as the front approaches the
                    // full-step solution. These are guesses, not substeps.
                    dt = (dt * 2.).min(dt + target * 0.25).min(target);
                    damping = 1.;
                    last = f64::INFINITY;
                    previous = last;
                    continue;
                }
                #[cfg(feature = "cuda")]
                if let Some(device) = &mut self.device {
                    device.accepted(&mut self.props, &mut self.state)?;
                    if !device.metric.as_ref().is_some_and(|m| m.verifying()) {
                        device.read_wells(&mut self.wells, false)?;
                    }
                }
                self.stats.max_cnv = self.stats.max_cnv.max(cnv);
                self.stats.max_balance = self.stats.max_balance.max(mb);
                self.stats.accepted += 1;
                return Ok(true);
            }
            if !cnv.is_finite() || it == max_newton {
                break;
            }
            if host_damping {
                if it > 2 && cnv > last * 1.1 {
                    // Endpoint continuation has a larger iteration budget.
                    // Use it to escape short cycles at moving phase fronts
                    // before resorting to an extra accepted substep.
                    let floor = if predict { 0.1 } else { 0.4 };
                    damping = (damping * 0.75).max(floor);
                } else if cnv < last * 0.35 && cnv < previous * 0.35 {
                    damping = 1.;
                }
                previous = last;
                last = cnv;
            }
            self.stats.newton += 1;
            let start = Instant::now();
            let ok = self.solve(opt.linear_tolerance)?;
            self.linear += start.elapsed();
            self.stats.linear += self.sys.iterations;
            if opt.verbose {
                eprintln!("  BiCGSTAB {} success {ok}", self.sys.iterations);
            }
            if !ok {
                break;
            }
            let start = Instant::now();
            #[cfg(feature = "cuda")]
            if let Some(device) = &mut self.device {
                if let Some(metric) = device.metric.as_ref().filter(|m| m.device_updates) {
                    if metric.verifying() {
                        host_update(&self.laws, &mut self.state, &self.sys.x, damping, old);
                    }
                    device.update(&mut self.state, damping)?;
                    self.update += start.elapsed();
                    continue;
                }
            }
            host_update(&self.laws, &mut self.state, &self.sys.x, damping, old);
            self.update += start.elapsed();
        }
        #[cfg(feature = "cuda")]
        if let Some(metric) = self.device.as_mut().and_then(|d| d.metric.as_mut()) {
            metric.rollback();
        }
        Ok(false)
    }
    fn samples(&self, globals: &[usize]) -> Vec<Sample> {
        self.state
            .iter()
            .enumerate()
            .map(|(i, s)| Sample {
                global: globals[i],
                sea: self.tracer.concentration[i],
                pressure: s.p,
                sw: s.sw,
                sg: s.sg(),
                rs: self.props[i].rs.0,
                rv: self.props[i].rv.0,
            })
            .collect()
    }

    fn transport_sea(&mut self, dt: f64, backend: Backend) -> Result<SeaReport, String> {
        #[cfg(feature = "cuda")]
        if matches!(backend, Backend::Gpu | Backend::GpuVerify) {
            return self.tracer.advance_device(
                dt,
                &self.pv,
                &self.props,
                &self.faces,
                &self.wells,
                self.device.as_ref().unwrap(),
            );
        }
        #[cfg(not(feature = "cuda"))]
        let _ = backend;
        self.tracer
            .advance(dt, &self.pv, &self.props, &self.faces, &self.wells)
    }

    fn advance(
        &mut self,
        schedule: Vec<wells::Interval>,
        opt: &Options,
        run: &HistoryOptions,
        mut progress: restart::Progress,
        mut emit: impl FnMut(&Self, f64, bool) -> Option<Vec<Completion>>,
    ) -> Result<Vec<Step>, String> {
        let mut day = progress.day;
        self.tracer.flow_tracers = run.flow_tracers;
        let mut audit = run.audit_tracer.as_deref().map(|name| {
            Audit::new(
                name,
                self.pv.len(),
                &self.faces,
                run.audit_reduction_target(),
            )
        });
        let mut reports = Vec::new();
        let mut old = vec![V::default(); self.props.len()];
        let (_, mut average) = self.accepted_totals(&mut old);
        let next = run.endpoints.partition_point(|&t| t <= day);
        let mut ends = run.endpoints[next..].iter().copied().peekable();
        // A long sequence of sub-day solves can accumulate material-balance
        // error even when every individual step passes the deck tolerance.
        // Keep the user's tolerance if it is already tighter.
        let mut transport_options = opt.clone();
        transport_options.balance = opt.balance.min(1e-9);
        for (i, mut interval) in schedule
            .into_iter()
            .take(progress.stop)
            .enumerate()
            .skip(progress.completed)
        {
            // Transfer only accepted completion state. Use the freshly parsed
            // control and target even if a well keeps the same name.
            let mut injector_stop = false;
            for w in &mut interval.wells {
                if let Some(old) = self.wells.iter().find(|prev| prev.name == w.name) {
                    injector_stop |= w.starts_injector_stop(old);
                    w.inherit(old);
                }
            }
            self.wells = std::mem::take(&mut interval.wells);
            let injecting = self
                .wells
                .iter()
                .any(|w| w.target > 0. && w.sea_concentration() > 0.);
            let mut max_dt = opt.max_dt.min(interval.max_dt);
            if run.event_steps && injector_stop {
                max_dt = max_dt.min(run.tracer_max_dt);
            }
            let mut planned = progress.proposal.unwrap_or(interval.initial_dt).min(max_dt);
            let mut dt = interval.initial_dt;
            while day < interval.days {
                let stop = ends.peek().copied().unwrap_or(interval.days);
                let tracking = run.endpoints.is_empty()
                    && !run.legacy_steps
                    && !run.newton_only
                    && !run.event_steps
                    && (injecting || progress.plume.dt.is_some());
                dt = if run.endpoints.is_empty() {
                    if run.legacy_steps {
                        dt.min(max_dt).min(stop - day)
                    } else {
                        let cap = if tracking {
                            max_dt.min(progress.plume.bound(run.tracer_max_dt, injecting))
                        } else {
                            max_dt
                        };
                        choose_dt(planned, cap, stop - day)
                    }
                } else {
                    (stop - day).min(opt.max_dt)
                };
                if !(dt.is_finite() && day + dt > day) {
                    return Err("invalid timestep".into());
                }
                #[cfg(feature = "cuda")]
                if let Some(device) = &mut self.device {
                    device.begin(&self.laws, &old)?;
                    if device.metric.is_some() {
                        self.completion_props();
                    }
                }
                let [pressure, rs, rv] = average;
                if !pressure.is_finite() {
                    return Err("empty hydrocarbon volume".into());
                }
                for w in &mut self.wells {
                    let first = w.cells().next().ok_or("well has no active connections")?;
                    w.prepare(&self.props, self.laws.pvt(first), pressure, rs, rv);
                }
                interval.rebalance(&mut self.wells, &self.props, &self.laws)?;
                let previous = self.state.clone();
                let wells = self.wells.clone();
                let mut start_newton = self.stats.newton;
                let mut cut = false;
                let tolerances = if tracking { &transport_options } else { opt };
                while !self.step(dt, &old, tolerances, false)? {
                    if !cut && run.endpoint_continuation {
                        self.stats.rejected += 1;
                        self.state.copy_from_slice(&previous);
                        self.wells.clone_from(&wells);
                        if self.step(dt, &old, tolerances, true)? {
                            break;
                        }
                    }
                    cut = true;
                    start_newton = self.stats.newton;
                    self.stats.rejected += 1;
                    dt *= 0.5;
                    if dt < 1e-4 || day + dt <= day {
                        return Err(format!("failed to converge at day {day}"));
                    }
                    self.state.copy_from_slice(&previous);
                    self.wells.clone_from(&wells);
                }
                day += dt;
                if (day - stop).abs() <= 1e-10 {
                    day = stop;
                    ends.next();
                }
                // Advance passive transport only after convergence, using
                // the accepted water fluxes before advancing hysteresis.
                let start = Instant::now();
                let sea = self.transport_sea(dt, run.backend)?;
                let diagnostic = audit
                    .as_mut()
                    .map(|a| a.advance(dt, &self.pv, &self.props, &self.faces, &self.wells))
                    .transpose()
                    .map_err(|e| format!("{e} at day {day}"))?;
                self.transport += start.elapsed();
                for (i, &s) in self.state.iter().enumerate() {
                    self.laws.accept(i, s);
                }
                let mut rates = V::default();
                let mut injection = V::default();
                for w in &self.wells {
                    if w.injector() {
                        injection = injection - V(w.q);
                    } else {
                        rates = rates + V(w.q);
                    }
                }
                progress.produced = progress.produced + rates * dt;
                progress.injected = progress.injected + injection * dt;
                if let Some(exchange) = &mut progress.exchange {
                    exchange.accept(&self.wells, &sea, dt);
                }
                let (inventory, current_average) = self.accepted_totals(&mut old);
                average = current_average;
                let error = inventory + progress.produced - progress.injected - progress.initial;
                for k in 0..3 {
                    self.stats.inventory_error[k] = self.stats.inventory_error[k]
                        .max(error.0[k].abs() / progress.initial.0[k].max(1.));
                }
                let report = day == interval.days;
                if tracking {
                    if run.field_tracer {
                        progress
                            .plume
                            .accept(dt, &sea, rates.0[1], run.tracer_max_dt);
                    } else {
                        progress
                            .plume
                            .accept_wells(dt, &sea, &self.wells, run.tracer_max_dt);
                    }
                }
                if opt.verbose {
                    eprintln!("accepted day {day:.8} dt {dt:.8} report {report}");
                }
                if report || !run.reports_only {
                    reports.push(Step {
                        completions: emit(self, day, report),
                        sea,
                        audit: diagnostic,
                        day,
                        report,
                        pressure: average[0],
                        rates: rates.0,
                        produced: progress.produced.0,
                        injection: injection.0,
                        injected: progress.injected.0,
                        inventory: inventory.0,
                        shut_wells: interval.shut_wells.clone(),
                        wells: self
                            .wells
                            .iter()
                            .map(|w| WellReport {
                                name: w.name.clone(),
                                bhp: w.bhp,
                                injector: w.injector(),
                                water_injector: w.water_injector(),
                                sea_concentration: w.sea_concentration(),
                                rates: w.q,
                            })
                            .collect(),
                    });
                }
                planned = next_dt(
                    planned,
                    dt,
                    self.stats.newton - start_newton,
                    cut,
                    interval.growth,
                )
                .min(max_dt);
                dt *= interval.growth;
            }
            progress.proposal = Some(planned);
            progress.completed = i + 1;
            progress.day = day;
            progress.checkpoint(self, run)?;
        }
        Ok(reports)
    }
}

pub fn first_interval(
    path: impl AsRef<Path>,
    opt: &Options,
    gpu: bool,
) -> Result<Solution, String> {
    simulate(
        path,
        opt,
        &HistoryOptions {
            backend: if gpu { Backend::Gpu } else { Backend::Cpu },
            ..Default::default()
        },
    )
}

/// Run a prefix of the schedule, retaining the full reservoir and well
/// state at report boundaries. Times and volumes are cumulative from START.
pub fn simulate(
    path: impl AsRef<Path>,
    opt: &Options,
    run: &HistoryOptions,
) -> Result<Solution, String> {
    let gpu = !matches!(run.backend, Backend::Cpu | Backend::Metal);
    #[cfg(not(all(feature = "metal", target_os = "macos")))]
    if run.backend == Backend::Metal {
        return Err("Metal history requires macOS and --features metal".into());
    }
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
    let mut r = Reservoir::read(path)?;
    let init = if r.input.keywords.contains_key("EQUIL") {
        Some(r.initialize()?)
    } else {
        None
    };
    let mut order = wells::DeclarationOrder::default();
    let schedule = if run.unrst.is_some() {
        order.stop = run.checkpoint_at.unwrap_or(run.intervals);
        wells::read_with_order(path, &r, run.intervals, &mut order)?
    } else {
        wells::read_schedule(path, &r, run.intervals)?
    };
    let first = schedule.first().ok_or("no dates requested")?;
    if run.endpoint_continuation && (gpu || run.endpoints.is_empty()) {
        return Err("endpoint continuation requires CPU or Metal and replay endpoints".into());
    }
    if let Some(tol) = run.audit_tolerance {
        if run.audit_tracer.is_none() || !(0. < tol && tol < 1.) {
            return Err(
                "audit tolerance requires --audit-tracer and a value strictly between 0 and 1"
                    .into(),
            );
        }
    }
    if let Some(name) = &run.audit_tracer {
        if !run.flow_tracers
            || run.backend != Backend::Cpu
            || run.restart.is_some()
            || run.eclipse_restart.is_some()
            || !first.tracer_names().any(|n| n == name)
        {
            return Err(
                "tracer audit requires a declared species, CPU, --flow-tracers and a fresh history"
                    .into(),
            );
        }
    }
    if schedule.iter().any(|entry| entry.vappars != first.vappars) {
        return Err("changing VAPPARS between intervals is unsupported".into());
    }
    if !run.tracer_max_dt.is_finite() || run.tracer_max_dt <= 0. {
        return Err("tracer timestep cap must be positive and finite".into());
    }
    if [
        run.legacy_steps,
        run.newton_only,
        run.field_tracer,
        run.event_steps,
        !run.endpoints.is_empty(),
    ]
    .into_iter()
    .filter(|&selected| selected)
    .count()
        > 1
    {
        return Err(
            "choose only one of legacy steps, Newton-only, field tracer, event steps or prescribed endpoints"
                .into(),
        );
    }
    if run.endpoint_snapshots && (run.endpoints.is_empty() || !run.snapshots || run.reports_only) {
        return Err("endpoint snapshots require --endpoints and step reporting".into());
    }
    if !run.endpoints.is_empty()
        && (run.endpoints.iter().any(|d| !d.is_finite() || *d <= 0.)
            || run.endpoints.windows(2).any(|p| p[0] >= p[1])
            || schedule
                .iter()
                .any(|entry| !run.endpoints.contains(&entry.days))
            || run.endpoints.last() != schedule.last().map(|entry| &entry.days))
    {
        return Err(
            "step endpoints must increase and include all requested DATES through the last date"
                .into(),
        );
    }
    let ids = restart::fingerprints(&r.input, &schedule, run);
    let [nx, ny, _] = r.grid.dims;
    let globals: Vec<_> = r.grid.cells.iter().map(|c| c.global).collect();
    let evaluate = |laws: &Properties, states: &[State]| {
        states
            .iter()
            .enumerate()
            .map(|(i, &s)| laws.eval(i, s))
            .collect::<Vec<_>>()
    };
    // Resolve omitted barriers from the original equilibrium before the
    // Eclipse exchange captures the threshold matrix. Never infer them
    // from a later restart state.
    let equilibrium = if let Some(initial) = init.as_deref() {
        let laws = Properties::new(&r.input, &r.grid, initial, first.vappars)?;
        let state: Vec<_> = initial.iter().map(primary).collect();
        let props = evaluate(&laws, &state);
        set_default_thresholds(&mut r, &props)?;
        Some((laws, state, props))
    } else {
        if r.input.keywords.get("THPRES").is_some_and(|rows| {
            rows.iter()
                .any(|row| row.len() == 2 || row.get(2).is_some_and(|v| v == "*"))
        }) {
            return Err("default THPRES needs original equilibrium pressures".into());
        }
        None
    };
    let eclipse = eclipse::Exchange::new(
        path,
        &r.input,
        &globals,
        &schedule,
        run,
        order,
        init.as_deref(),
    )?;
    drop(init);
    let (laws, state, props) = if let Some(initial) = equilibrium {
        initial
    } else {
        let (state, pcow) = eclipse
            .as_ref()
            .ok_or("need EQUIL or an Eclipse restart")?
            .initial_state()?;
        let laws = Properties::from_restart(&r.input, &r.grid, &state, pcow, first.vappars)?;
        let props = evaluate(&laws, &state);
        (laws, state, props)
    };
    let reconstructed_initial = eclipse.as_ref().is_some_and(|e| e.from_solution);
    let active = state.len();
    let pv: Vec<_> = r.grid.cells.iter().map(|c| c.pv).collect();
    if opt.verbose && r.input.keywords.contains_key("THPRES") {
        let mut resolved: Vec<_> = thresholds(&r.input)?.into_iter().collect();
        resolved.sort_by_key(|entry| entry.0);
        for ((a, b), t) in resolved {
            eprintln!("THPRES {a} {b} {t}");
        }
    }
    let (sys, faces) = system(r, &schedule, gpu)?;
    let threshold_faces = faces.iter().filter(|f| f.threshold > 0.).count();
    #[cfg(feature = "cuda")]
    let device = if gpu {
        let mut d = crate::blackoil::linear::Solver::new(&sys, &faces)?;
        if run.backend != Backend::GpuLinear {
            d.init_metric(&sys, &faces, &laws, &pv, &schedule, run.backend)?;
        }
        Some(d)
    } else {
        None
    };
    let mut model = Model {
        tracer: Tracer::new(active),
        transport: Duration::ZERO,
        sys,
        faces,
        laws,
        volume: pv.iter().sum(),
        pv,
        state,
        props,
        wells: vec![],
        stats: Stats {
            active,
            ..Stats::default()
        },
        linear: Duration::ZERO,
        assembly: Duration::ZERO,
        update: Duration::ZERO,
        assemblies: 0,
        #[cfg(feature = "cuda")]
        device,
    };
    #[cfg(all(feature = "metal", target_os = "macos"))]
    if run.backend == Backend::Metal {
        model.sys.metal = Some(crate::metal::Product::new(&model.sys.row, &model.sys.col)?);
    }
    let progress = restart::Progress::new(&mut model, ids, &schedule, run, eclipse)?;
    let initial = progress.initial.0;
    let setup = start.elapsed();
    let start = Instant::now();
    let mut snapshots = vec![];
    let collect = |model: &Model| {
        let mut completions = Vec::new();
        for w in &model.wells {
            for (i, pressure, rates) in w.perforations() {
                let g = globals[i];
                completions.push(Completion {
                    well: w.name.clone(),
                    ijk: [g % nx + 1, g / nx % ny + 1, g / (nx * ny) + 1],
                    pressure,
                    rates,
                });
            }
        }
        completions
    };
    let steps = model.advance(schedule, opt, run, progress, |m, day, report| {
        if run.snapshots
            && (report
                || (run.endpoint_snapshots
                    && run
                        .endpoints
                        .binary_search_by(|v| v.total_cmp(&day))
                        .is_ok()))
        {
            snapshots.push((day, m.samples(&globals)))
        }
        run.completion_history.then(|| collect(m))
    })?;
    let simulation = start.elapsed();
    let cells = model.samples(&globals);
    let completions = collect(&model);
    #[cfg(feature = "cuda")]
    let (
        gpu_assemblies,
        max_matrix_difference,
        max_residual_difference,
        gpu_updates,
        max_update_difference,
    ) = model
        .device
        .as_ref()
        .and_then(|d| d.metric.as_ref())
        .map_or((0, 0., 0., 0, 0.), |m| {
            (
                m.calls,
                m.max_matrix,
                m.max_residual,
                m.updates,
                m.max_update,
            )
        });
    #[cfg(not(feature = "cuda"))]
    let (
        gpu_assemblies,
        max_matrix_difference,
        max_residual_difference,
        gpu_updates,
        max_update_difference,
    ) = (0, 0., 0., 0, 0.);
    #[cfg(feature = "cuda")]
    let (gpu_well_solves, gpu_damping_updates, max_well_difference) = model
        .device
        .as_ref()
        .and_then(|d| d.metric.as_ref())
        .map_or((0, 0, 0.), |m| {
            (
                m.well_solves,
                if m.device_wells { m.updates } else { 0 },
                m.max_well,
            )
        });
    #[cfg(not(feature = "cuda"))]
    let (gpu_well_solves, gpu_damping_updates, max_well_difference) = (0, 0, 0.);
    #[cfg(all(feature = "metal", target_os = "macos"))]
    let (metal_products, metal_retries) = model
        .sys
        .metal
        .as_ref()
        .map_or((0, 0), |m| (m.products, m.retries));
    #[cfg(not(all(feature = "metal", target_os = "macos")))]
    let (metal_products, metal_retries) = (0, 0);
    Ok(Solution {
        metal_products,
        metal_retries,
        gpu_well_solves,
        gpu_damping_updates,
        max_well_difference,
        transport: model.transport,
        gpu_tracer_steps: model.tracer.gpu_steps,
        max_tracer_difference: model.tracer.max_difference,
        snapshots,
        assembly: model.assembly,
        update: model.update,
        assemblies: model.assemblies,
        gpu_assemblies,
        gpu_updates,
        max_update_difference,
        max_matrix_difference,
        max_residual_difference,
        completions,
        stats: model.stats,
        steps,
        cells,
        initial,
        reconstructed_initial,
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
    fn only_intermediate_well_failures_allow_a_new_timestep() {
        let well = || AssemblyError::Well("no bracket at the pressure limit".into());
        assert!(well().retry(1, false).is_ok());
        assert_eq!(
            well().retry(0, false).unwrap_err(),
            "no bracket at the pressure limit"
        );
        for it in [0, 1, 18] {
            assert_eq!(
                AssemblyError::from("backend failed".to_owned())
                    .retry(it, false)
                    .unwrap_err(),
                "backend failed"
            );
        }
    }

    #[test]
    fn producer_feedback_sees_opposing_fronts_and_resets_after_shut_in() {
        let mut controller = Breakthrough::default();
        let cap = HistoryOptions::default().tracer_max_dt;
        assert_eq!(controller.bound(cap, true), 0.25);
        assert_eq!(
            controller.well_change([("A", 1e-8), ("B", 2e-8)].into_iter()),
            0.
        );
        // Same field concentration at equal water rates, different arrivals.
        let change = controller.well_change([("B", 1e-8), ("A", 2e-8)].into_iter());
        assert!((change - 2_f64.ln()).abs() < 1e-4);
        controller.adjust(cap, cap, change / 0.16);
        assert_eq!(controller.dt, Some(0.125));
        assert_eq!(controller.well_change([("A", 2e-8)].into_iter()), 0.);
        assert_eq!(
            controller.well_change([("B", 1.), ("A", 2e-8)].into_iter()),
            0.
        );
        assert_eq!(controller.well_change(std::iter::empty()), 0.);
        assert!(controller.flowing.is_empty());
    }

    #[test]
    fn breakthrough_tracks_the_front_and_dilute_tail() {
        let mut controller = Breakthrough::default();
        let mut sea = SeaReport::default();
        assert!(controller.bound(1., false).is_infinite());
        assert_eq!(controller.bound(1., true), 0.5);
        controller.accept(1., &sea, 1., 1.);
        assert!(controller.dt.is_none());

        sea.injected = 1.;
        sea.max_change = 0.2;
        controller.accept(0.5, &sea, 1., 1.);
        assert_eq!(controller.bound(1., false), 0.25);
        sea.max_change = 0.;
        sea.production_rate = 1e-8;
        controller.accept(0.25, &sea, 10., 1.);
        assert_eq!(controller.bound(1., false), 0.125);
        sea.production_rate = 0.;
        controller.accept(0.125, &sea, 0., 1.);
        assert_eq!(controller.concentration, 1e-9);
        assert_eq!(controller.bound(1., false), 0.1875);
        assert_eq!(controller.bound(0.05, true), 0.05);
        controller.accept(0.01, &sea, 0., 1.);
        assert_eq!(controller.bound(1., false), 0.1875);
    }

    #[test]
    fn adaptive_steps_handle_boundaries_iterations_and_retries() {
        assert_eq!(choose_dt(10., 10., 21.), 7.);
        assert_eq!(choose_dt(9., 10., 10.), 5.);
        assert_eq!(choose_dt(10., 10., 1.), 1.);
        assert_eq!(next_dt(10., 1., 4, false, 3.), 10.);
        assert_eq!(next_dt(10., 5., 4, true, 3.), 5.);
        assert_eq!(next_dt(10., 10., 11, false, 3.), 8.);
        assert_eq!(next_dt(10., 10., 14, false, 3.), 5.);
        assert_eq!(next_dt(2., 2., 5, false, 3.), 6.);
    }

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
    fn absent_oil_density_can_reverse_the_gravity_head() {
        let mut system = System::new(vec![vec![1], vec![0]]);
        let face = Face {
            i: 0,
            j: 1,
            ij: 1,
            ji: 2,
            gravity: -0.0004903325,
            trans: 12.,
            threshold: 0.,
        };
        // Water fills the receiver. Its oil mobility vanishes. Hold the
        // pressure drop halfway between the two possible gravity heads.
        // Only the denser, undersaturated receiving oil admits inflow.
        let head = |rho: f64| (714. + rho) * face.gravity;
        let mut donor = Props::default();
        donor.pressure[0] = c(320. + (head(681.) + head(714.)) / 2.);
        donor.rho[0] = c(714.);
        donor.mob[0] = c(1.);
        donor.rs = c(128.8);
        let mut receiver = Props::default();
        receiver.pressure[0] = c(320.);
        for (rho, expected) in [(681., 0.), (714., 12. * (head(681.) - head(714.)) / 2.)] {
            receiver.rho[0] = c(rho);
            system.rhs.fill(V::default());
            fluxes::<true>(
                std::slice::from_ref(&face),
                &[donor, receiver],
                &mut system,
                false,
            );
            let q = system.rhs[0].0;
            assert!((q[0] - expected).abs() < 1e-11);
            assert_eq!(q[1], 0.);
            assert_eq!(q[2], q[0] * 128.8);
            assert_eq!(system.rhs[1].0, q.map(|x| -x));
        }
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
            fluxes::<true>(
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

#[cfg(test)]
mod threshold_tests {
    use super::*;
    use crate::fluid::c;

    #[test]
    fn equilibrium_threshold_uses_mobile_upstream_potential_only() {
        let mut r = Reservoir::read("tests/corner.DATA").unwrap();
        r.input
            .arrays
            .insert("EQLNUM".into(), vec![1., 2., 1., 2., 1., 2.]);
        r.input.keywords.insert(
            "THPRES".into(),
            vec![
                vec!["2".into(), "1".into(), "*".into()],
                vec!["1".into(), "3".into(), "12".into()],
            ],
        );
        let mut props = vec![Props::default(); 6];
        for (i, p) in props.iter_mut().enumerate() {
            // Hydrostatic water is mobile, oil is mobile only on side 2.
            p.rho[1] = c(1000.);
            p.pressure[1] = c(r.grid.cells[i].depth * 9.80665e-2);
            p.mob[1] = c(1.);
            p.pressure[0] = c([50., 20., 80., 82., 76., 80.][i]);
            p.mob[0] = c((i % 2) as f64);
            p.pressure[2] = c(100. * (i % 2) as f64);
        }
        set_default_thresholds(&mut r, &props).unwrap();
        let barriers = thresholds(&r.input).unwrap();
        // On the sloping fault, blocks 4 and 5 overlap across layers.
        assert_eq!(barriers[&(1, 2)], 82. - 76.);
        assert_eq!(barriers[&(1, 3)], 12.);
    }
}
