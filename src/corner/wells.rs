//! History producers and gas or water injectors with explicit METRIC well indices. Surface component
//! rates are oil, water, gas (m³/day), positive from cell to well.
use super::properties::undersaturated_oil;
use crate::fluid::{c, Fluid, Props, D};
use crate::linear::{System, V};
use std::collections::{BTreeMap, BTreeSet};

#[cfg(feature = "cuda")]
pub(crate) mod device;
mod schedule;
#[cfg(test)]
mod tests;
pub use schedule::{read_all_schedule, read_schedule, WellTest};
pub(super) use schedule::{read_with_order, DeclarationOrder};

#[derive(Default, Clone, Debug)]
pub struct Interval {
    /// End of the interval, as elapsed days from START.
    pub days: f64,
    pub initial_dt: f64,
    pub max_dt: f64,
    pub growth: f64,
    pub vappars: [f64; 2],
    /// Wells and connections participating in the reservoir equations.
    pub wells: Vec<Well>,
    /// Declared wells absent from the equations, including those with
    /// all connections closed. Zero-rate wells with crossflow stay active.
    pub shut_wells: Vec<String>,
    start: f64,
    drsdt: Option<f64>,
    tracers: BTreeSet<String>,
    groups: schedule::Groups,
    injection_tables: BTreeSet<usize>,
    restart_requested: bool,
}

#[derive(Default, Clone, Copy, PartialEq, Debug)]
enum Control {
    #[default]
    Unspecified,
    Voidage,
    Stopped,
    GasRate,
    WaterRate,
    GroupProducer,
    Rate(Production),
}

/// Producer target basis. RESV uses reservoir volumes, all others use
/// surface volumes. Discriminants are shared with cuda/metric_wells.cuh.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(i32)]
pub enum Production {
    Oil = -2,
    Water = -3,
    Gas = -4,
    Liquid = -5,
    Reservoir = -6,
}

#[derive(Default, Clone, Debug)]
pub struct Well {
    pub name: String,
    /// Direct group given by WELSPECS.
    pub group: String,
    pub bhp: f64,
    pub q: [f64; 3],
    pub target: f64,
    limit: f64,
    bhp_limited: bool,
    datum: Option<f64>,
    recompleted: bool,
    // A replacement top completion has no accepted circulating column
    // at the preceding report. The flag belongs to this interval only.
    new_datum_leg: bool,
    shut: bool,
    stop: bool,
    group_rate: bool,
    pub test: Option<WellTest>,
    control: Control,
    observed: [f64; 3],
    sea: f64,
    pub(super) tracers: BTreeMap<String, f64>,
    pub(super) perf: Vec<Perf>,
    field: [f64; 3],
}

#[derive(Default, Clone, Debug)]
pub(super) struct Perf {
    cell: usize,
    shut: bool,
    wi: f64,
    depth: f64,
    pub(super) head: f64,
    pub(super) q: [f64; 3],
}

// Volume occupied by surface components at local reservoir conditions.
// First invert the mutual dissolution/vaporization, then apply B factors.
fn volume([o, w, g]: [D; 3], [bo, bw, bg]: [D; 3], rs: D, rv: D) -> D {
    ((o - rv * g) / bo + (g - rs * o) / bg) / (c(1.) - rs * rv) + w / bw
}

fn ratios([o, _, g]: [D; 3], rs: f64, rv: f64) -> (D, D) {
    let rs = if o.0 > 0. && g.0 < rs * o.0 {
        g / o
    } else {
        c(rs)
    };
    let rv = if g.0 > 0. && o.0 < rv * g.0 {
        o / g
    } else {
        c(rv)
    };
    (rs, rv)
}

// Convert the observed and the calculated production independently: their
// gas-oil ratios can be on opposite sides of the field-average solution GOR.
fn voidage(f: &Fluid, [p, rs, rv]: [f64; 3], q: [D; 3]) -> D {
    let (rs, rv) = ratios(q, rs, rv);
    let p = c(p);
    let b = [
        undersaturated_oil(f, p, rs)[0],
        f.water_pvt(p)[0],
        f.gas_pvt(p, rv)[0],
    ];
    volume(q, b, rs, rv)
}

fn local_density(v: &Props) -> f64 {
    let mut mass = 0.;
    let mut total = 0.;
    for k in 0..3 {
        let mobility = v.mob[k].0 / v.b[k].0;
        mass += v.rho[k].0 * mobility;
        total += mobility;
    }
    if total > 0. {
        mass / total
    } else {
        v.rho[0].0
    }
}

impl Well {
    pub fn injector(&self) -> bool {
        matches!(self.control, Control::GasRate | Control::WaterRate)
    }

    pub fn water_injector(&self) -> bool {
        self.control == Control::WaterRate
    }

    /// The concentration applies to the external water stream. A change
    /// to gas injection suspends it until the well returns to water.
    pub fn sea_concentration(&self) -> f64 {
        if self.water_injector() {
            self.sea
        } else {
            0.
        }
    }

    /// Concentration of a named passive tracer in the external water stream.
    /// A concentration set by WTRACER persists across changes of phase.
    pub fn tracer_concentration(&self, name: &str) -> f64 {
        if name == "SEA" {
            self.sea_concentration()
        } else if self.water_injector() {
            self.tracers.get(name).copied().unwrap_or_default()
        } else {
            0.
        }
    }

    pub(super) fn tracer_source(&self, name: &str, gross: bool) -> f64 {
        if !gross {
            return (-self.q[1]).max(0.) * self.tracer_concentration(name);
        }
        // WTRACER is a connection boundary concentration in OPM Flow,
        // including water entering a cell by wellbore crossflow.
        let c = if name == "SEA" {
            self.sea
        } else {
            self.tracers.get(name).copied().unwrap_or_default()
        };
        c * self.perf.iter().map(|p| (-p.q[1]).max(0.)).sum::<f64>()
    }

    pub(super) fn tracer_return(&self, cells: &[f64]) -> (f64, f64) {
        let mut incoming = 0.;
        let mut tracer = 0.;
        for p in &self.perf {
            let water = p.q[1].max(0.);
            incoming += water;
            tracer += water * cells[p.cell];
        }
        // Flow ignores producer crossflow with less than 10 L/day
        // net water. No returning injector stream counts as production.
        if self.injector()
            || incoming == 0.
            || self.q[1] <= 0.
            || (self.q[1] < incoming && self.q[1] <= 0.01)
        {
            (0., tracer)
        } else {
            let mixed = tracer / incoming.max(self.q[1]);
            (mixed, (incoming - self.q[1]).max(0.) * mixed)
        }
    }

    /// Keep the declared control, but balance internal crossflow at zero
    /// net rate. History RESV is converted to a target only in prepare(),
    /// after inheritance, so test the observed components directly.
    fn equation(&self) -> Control {
        if (self.control == Control::Voidage && self.observed == [0.; 3])
            || ((self.injector() || matches!(self.control, Control::Rate(_))) && self.target == 0.)
        {
            Control::Stopped
        } else {
            self.control
        }
    }

    fn stopped(&self) -> bool {
        self.equation() == Control::Stopped
    }

    pub(super) fn starts_injector_stop(&self, previous: &Self) -> bool {
        self.injector()
            && self.stopped()
            && !self.group_rate
            && previous.injector()
            && (previous.q[1] < -1e-10 || previous.q[2] < -1e-10)
    }

    /// A zero-target injector retains its pressure column. Never use a
    /// stopped well's internal crossflow to seed a restart.
    pub fn inherit(&mut self, old: &Self) {
        if self.name != old.name || self.control != old.control || self.datum != old.datum {
            return;
        }
        let same_path = self.cells().eq(old.cells());
        if self.injector() && self.stopped() {
            self.bhp = old.bhp;
            self.recompleted = !same_path;
            self.new_datum_leg =
                self.perf.first().map(|p| p.cell) != old.perf.first().map(|p| p.cell);
            if same_path {
                for (p, previous) in self.perf.iter_mut().zip(&old.perf) {
                    p.head = previous.head;
                    if old.stopped() {
                        p.q = previous.q;
                    }
                }
            }
            return;
        }
        if !same_path || self.stopped() != old.stopped() {
            return;
        }
        self.bhp = old.bhp;
        self.q = old.q;
        for (p, previous) in self.perf.iter_mut().zip(&old.perf) {
            p.head = previous.head;
            p.q = previous.q;
        }
    }

    pub fn cells(&self) -> impl Iterator<Item = usize> + '_ {
        self.perf.iter().map(|p| p.cell)
    }

    /// Active-cell index, flowing pressure (bar) and signed surface rates.
    pub fn perforations(&self) -> impl Iterator<Item = (usize, f64, [f64; 3])> + '_ {
        self.perf.iter().map(|p| (p.cell, self.bhp + p.head, p.q))
    }

    /// Datum, BHP bound and the Eclipse active control code for output.
    pub(super) fn restart_controls(&self) -> (f64, f64, i32) {
        let control = match self.equation() {
            _ if self.bhp_limited => 7,
            // The history target can be zero with RESV still in force.
            _ if self.control == Control::Voidage => 5,
            Control::WaterRate | Control::Rate(Production::Water) => 2,
            Control::GasRate | Control::Rate(Production::Gas) => 3,
            Control::Rate(Production::Liquid) => 4,
            Control::Rate(Production::Reservoir) => 5,
            _ => 1,
        };
        (self.datum.unwrap(), self.limit, control)
    }

    pub(super) fn restart_connections(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.perf.iter().map(|p| (p.wi, p.depth))
    }

    /// Freeze conversion conditions and hydrostatic heads for one timestep.
    /// Use the previous accepted flow below each segment, including signed
    /// depth differences for deviated wells. A stopped well has no net flow.
    pub(super) fn prepare(&mut self, props: &[Props], f: &Fluid, pressure: f64, rs: f64, rv: f64) {
        self.field = [pressure, rs, rv];
        if !self.injector() && !matches!(self.control, Control::Rate(_)) {
            self.target = voidage(f, self.field, self.observed.map(c)).0;
        }
        self.heads(props, f);
    }

    fn heads(&mut self, props: &[Props], f: &Fluid) {
        let mut flow = V::default();
        let crossflow =
            self.injector() && self.stopped() && self.perf.iter().any(|p| V(p.q).norm() > 1e-12);
        let cell_pressures = self.recompleted || self.bhp == 0.;
        self.recompleted = false;
        for j in (0..self.perf.len()).rev() {
            let perf = &self.perf[j];
            let (z, h) = if j == 0 {
                (self.datum.unwrap(), 0.)
            } else {
                (self.perf[j - 1].depth, self.perf[j - 1].head)
            };
            flow = flow + V(perf.q);
            // A new upper completion can tap an entirely different layer.
            // Its in-situ mixture cannot describe the existing fluid above
            // the workover. Retain the injection phase in that stagnant leg
            // until there is a full report with the new completion path.
            let stagnant = j == 0 && self.injector() && self.stopped();
            // Perforations can exchange water and gas below a stopped
            // water injector. No returning stream traverses the liquid
            // column above the first connection. Flash the retained water
            // there even when the connected cell contains free gas.
            let rho = if stagnant && crossflow && !self.new_datum_leg && !self.water_injector() {
                // Net flow at the datum is zero. Inferring its composition
                // from a cancellation residual is ill-conditioned. Use the
                // adjacent cell's in-situ phase holdup for the stagnant leg.
                // This common head shift changes BHP, not crossflow rates.
                let v = &props[perf.cell];
                let mass = (0..3).map(|k| v.mass[k].0 * f.rho[k]).sum::<f64>();
                mass / volume(v.mass, v.b, v.rs, v.rv).0
            } else if self.injector() && (stagnant || flow.norm() < 1e-12) {
                let mut p = props[perf.cell].pressure[0];
                if self.stopped() {
                    // The stagnant injection column retains its specified
                    // phase. Flash at the last accepted segment midpoint.
                    // A changed path has no consistent flowing pressures,
                    // so initialize every connection from its own cell.
                    let below = if cell_pressures {
                        p.0
                    } else {
                        self.bhp + perf.head
                    };
                    let above = if j == 0 {
                        if self.bhp > 0. {
                            self.bhp
                        } else {
                            below
                        }
                    } else if cell_pressures {
                        props[self.perf[j - 1].cell].pressure[0].0
                    } else {
                        self.bhp + h
                    };
                    p = c((above + below) * 0.5);
                }
                if self.water_injector() {
                    f.rho[1] * f.water_pvt(p)[0].0
                } else {
                    f.rho[2] * f.gas_pvt(p, c(0.))[0].0
                }
            } else if (self.stopped() && !self.injector()) || flow.norm() < 1e-12 {
                local_density(&props[perf.cell])
            } else {
                let p = c(self.bhp + (h + perf.head) * 0.5);
                let limits = [p.0, f.sat_rs(p).0, f.sat_rv(p).0];
                let q = flow.0.map(f64::abs);
                let mass = (0..3).map(|i| q[i] * f.rho[i]).sum::<f64>();
                let volume = if self.water_injector() && !self.stopped() {
                    // Segment crossflow can carry dissolved gas while the
                    // water supply carries neither oil nor gas. Split the
                    // segment stream locally, but evaluate the formation
                    // factors at the zero surface solution ratios.
                    let (rs, rv) = ratios(q.map(c), limits[1], limits[2]);
                    let b = [
                        undersaturated_oil(f, p, c(0.))[0],
                        f.water_pvt(p)[0],
                        f.gas_pvt(p, c(0.))[0],
                    ];
                    volume(q.map(c), b, rs, rv)
                } else {
                    voidage(f, limits, q.map(c))
                };
                mass / volume.0
            };
            self.perf[j].head = (perf.depth - z) * (9.80665 / 1e5) * rho;
        }
        let mut head = 0.;
        for perf in &mut self.perf {
            head += perf.head;
            perf.head = head;
        }
    }

    // At BHP b, all inflows mix before flowing back to any lower-pressure
    // cells. A single zero-net-flow equation thus balances *each* component,
    // including when the well has zero ORAT and internal crossflow.
    // 'active' selects one cell's three AD directions, or none for d/dx.
    fn rates(
        &self,
        props: &[Props],
        f: &Fluid,
        x: D,
        active: Option<usize>,
        q: &mut [[D; 3]],
    ) -> D {
        // Injection adds a surface water or gas stream to any reservoir inflows.
        // At the pressure ceiling the local unknown changes from BHP to
        // signed injection rate. The residual decreases with x in either mode.
        let component = if self.water_injector() { 1 } else { 2 };
        let (b, stream) = if self.bhp_limited && self.injector() {
            (c(self.limit), -x)
        } else if self.injector() {
            (x, c(self.target))
        } else {
            (x, c(0.))
        };
        let mut mix = [c(0.); 3];
        mix[component] = stream;
        for (p, row) in self.perf.iter().zip(q.iter_mut()) {
            let v = &props[p.cell];
            let local = |x: D| if active == Some(p.cell) { x } else { c(x.0) };
            let dp = local(v.pressure[0]) - c(p.head) - b;
            if dp.0 >= 0. {
                *row = [
                    v.mob[0] + v.rv * v.mob[2],
                    v.mob[1],
                    v.mob[2] + v.rs * v.mob[0],
                ]
                .map(|x| local(x) * dp * p.wi);
                for k in 0..3 {
                    mix[k] = mix[k] + row[k];
                }
            }
        }
        let mut fraction = c(1.);
        for (p, row) in self.perf.iter().zip(q.iter_mut()) {
            let v = &props[p.cell];
            let local = |x: D| if active == Some(p.cell) { x } else { c(x.0) };
            let dp = local(v.pressure[0]) - c(p.head) - b;
            if dp.0 < 0. {
                let mob = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
                let vol = volume(mix, v.b.map(local), local(v.rs), local(v.rv));
                let back = local(mob) * dp * p.wi / vol;
                *row = mix.map(|x| x * back);
                fraction = fraction + back;
            }
        }
        if self.injector() && !self.stopped() {
            return mix[component] * fraction;
        }
        // At a binding producer floor the root is pressure itself. This
        // keeps the flux Jacobian at constant BHP, including crossflow.
        if self.bhp_limited {
            return c(self.limit) - x;
        }
        let rate = match self.equation() {
            Control::Stopped => mix[0] + mix[1] + mix[2],
            Control::Rate(Production::Oil) => mix[0],
            Control::Rate(Production::Water) => mix[1],
            Control::Rate(Production::Gas) => mix[2],
            Control::Rate(Production::Liquid) => mix[0] + mix[1],
            Control::Rate(Production::Reservoir) | Control::Voidage => voidage(f, self.field, mix),
            _ => unreachable!("schedule must resolve well controls before assembly"),
        };
        rate * fraction - c(self.target)
    }

    // The pressure cap and non-return constraint can bind together,
    // especially when changing injection phase. Isolate the connections
    // at this iterate. A zero slope signals an identically zero Jacobian.
    // Never latch this state: the next assembly tests deliverability again.
    fn no_delivery(&mut self) -> (f64, f64) {
        self.bhp_limited = true;
        self.bhp = self.limit;
        self.q = [0.; 3];
        for p in &mut self.perf {
            p.q = self.q;
        }
        (0., 0.)
    }

    // Safeguard the BHP Newton solve across changes in flow direction.
    fn solve(
        &mut self,
        props: &[Props],
        f: &Fluid,
        q: &mut [[D; 3]],
    ) -> Result<(f64, f64), String> {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for p in &self.perf {
            let pressure = props[p.cell].pressure[0].0 - p.head;
            lo = lo.min(pressure);
            hi = hi.max(pressure);
        }
        self.bhp_limited = false;
        if self.injector() && !self.stopped() {
            let max_pressure = hi;
            hi = self.limit;
            if self.rates(props, f, c(hi), None, q).0 > 0. {
                self.bhp_limited = true;
                if max_pressure > self.limit {
                    // Test the zero external stream with all components.
                    // The injected component alone may be absent in inflow.
                    self.rates(props, f, c(0.), None, q);
                    if q.iter().flatten().map(|v| v.0).sum::<f64>() >= 0. {
                        return Ok(self.no_delivery());
                    }
                }
                lo = -self.target;
                hi = 0.;
            }
        } else if matches!(self.equation(), Control::Rate(_) | Control::Voidage) {
            lo = self.limit;
            if hi <= lo {
                return Ok(self.no_delivery());
            }
            if self.rates(props, f, c(lo), None, q).0 <= 0. {
                self.bhp_limited = true;
                hi = lo;
            }
        }
        let mut x = (lo + hi) * 0.5;
        let mut iterations = 0;
        let slope = loop {
            let error = self.rates(props, f, D(x, V([1., 0., 0.])), None, q);
            let slope = error.1 .0[0];
            if !error.0.is_finite() || !slope.is_finite() {
                return Err(format!("invalid productivity for {}", self.name));
            }
            // Switching the direction of a completion also changes the
            // mixed stream. The residual can rise locally away from a
            // physical root. Keep the bracket and bisect on that branch.
            if slope < 0. && (error.0.abs() <= 1e-9 || (error.0 / slope).abs() < 1e-12) {
                break slope;
            }
            iterations += 1;
            if iterations >= 50 || hi - lo < 1e-13 {
                return Err(format!(
                    "{} could not meet history target within BHP bounds",
                    self.name
                ));
            }
            if error.0 > 0. {
                lo = x;
            } else {
                hi = x;
            }
            let next = if slope < 0. {
                x - error.0 / slope
            } else {
                (lo + hi) * 0.5
            };
            x = if lo < next && next < hi {
                next
            } else {
                (lo + hi) * 0.5
            };
        };
        self.bhp = if self.bhp_limited { self.limit } else { x };
        self.q = [0.; 3];
        for (p, row) in self.perf.iter_mut().zip(q) {
            p.q = row.map(|x| x.0);
            for k in 0..3 {
                self.q[k] += p.q[k];
            }
        }
        if self.stopped() {
            self.q = [0.; 3];
        } else if self.bhp_limited && !self.injector() {
            if self.q.iter().any(|q| *q < -1e-8) {
                return Ok(self.no_delivery());
            }
        } else if self.bhp_limited {
            // When the limiting BHP cannot sustain injection, the signed
            // stream may approach zero without balancing crossflow. Reject
            // that spurious root rather than producing from an injector.
            let component = if self.water_injector() { 1 } else { 2 };
            for k in 0..3 {
                let expected = if k == component { x } else { 0. };
                let scale = self.perf.iter().map(|p| p.q[k].abs()).sum::<f64>();
                if (self.q[k] - expected).abs() > 1e-7 * scale.max(1.) {
                    return Err(format!("{} cannot inject at BHP limit", self.name));
                }
            }
        }
        Ok((x, slope))
    }

    /// Eliminate BHP locally and differentiate the constraint implicitly.
    pub(super) fn assemble(
        &mut self,
        props: &[Props],
        f: &Fluid,
        sys: &mut System,
    ) -> Result<(), String> {
        let mut q = vec![[c(0.); 3]; self.perf.len()];
        if self.bhp == 0. && !self.stopped() {
            // At startup there is no accepted column. Predict the flows
            // from local densities and flash that column once at the
            // resulting flowing pressures before coupling.
            self.solve(props, f, &mut q)?;
            self.heads(props, f);
        }
        let (x, slope) = self.solve(props, f, &mut q)?;
        if slope == 0. {
            return Ok(());
        }
        for p in &self.perf {
            sys.rhs[p.cell] = sys.rhs[p.cell] + V(p.q);
        }
        let mut jac = q.clone();
        for j in self.cells() {
            let error = self.rates(props, f, c(x), Some(j), &mut jac);
            let dx = error.1 * (-1. / slope);
            for ((p, deriv), partial) in self.perf.iter().zip(&jac).zip(&q) {
                let e = sys.index(p.cell, j);
                for k in 0..3 {
                    let row = &mut sys.a[e].0[k];
                    *row = *row + deriv[k].1 + dx * partial[k].1 .0[0];
                }
            }
        }
        Ok(())
    }
}
