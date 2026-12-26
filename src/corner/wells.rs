//! History producers and gas or water injectors with explicit METRIC well indices. Surface component
//! rates are oil, water, gas (m³/day), positive from cell to well.
use super::properties::undersaturated_oil;
use crate::fluid::{c, Fluid, Props, D};
use crate::linear::{System, V};

#[cfg(feature = "cuda")]
pub(crate) mod device;
mod schedule;
#[cfg(test)]
mod tests;
pub use schedule::read_schedule;

#[derive(Default, Clone)]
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
    sea_declared: bool,
}

#[derive(Default, Clone, Copy, PartialEq)]
enum Control {
    #[default]
    Unspecified,
    Voidage,
    Stopped,
    GasRate,
    WaterRate,
}

#[derive(Default, Clone)]
pub struct Well {
    pub name: String,
    pub bhp: f64,
    pub q: [f64; 3],
    pub target: f64,
    limit: f64,
    bhp_limited: bool,
    datum: Option<f64>,
    recompleted: bool,
    shut: bool,
    control: Control,
    observed: [f64; 3],
    sea: f64,
    perf: Vec<Perf>,
    field: [f64; 3],
}

#[derive(Default, Clone)]
struct Perf {
    cell: usize,
    shut: bool,
    wi: f64,
    depth: f64,
    head: f64,
    q: [f64; 3],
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

    /// A zero-target injector keeps its identity in the reported schedule
    /// but shares the zero-net-flow equation with stopped producers.
    fn equation(&self) -> Control {
        if self.injector() && self.target == 0. {
            Control::Stopped
        } else {
            self.control
        }
    }

    fn stopped(&self) -> bool {
        self.equation() == Control::Stopped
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
            if same_path {
                for (p, previous) in self.perf.iter_mut().zip(&old.perf) {
                    p.head = previous.head;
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

    /// Freeze conversion conditions and hydrostatic heads for one timestep.
    /// Use the previous accepted flow below each segment, including signed
    /// depth differences for deviated wells. A stopped well has no net flow.
    pub fn prepare(&mut self, props: &[Props], f: &Fluid, pressure: f64, rs: f64, rv: f64) {
        self.field = [pressure, rs, rv];
        if !self.injector() {
            self.target = voidage(f, self.field, self.observed.map(c)).0;
        }
        self.heads(props, f);
    }

    fn heads(&mut self, props: &[Props], f: &Fluid) {
        let mut flow = V::default();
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
            let rho = if self.injector() && (self.stopped() || flow.norm() < 1e-12) {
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
            } else if self.stopped() || flow.norm() < 1e-12 {
                local_density(&props[perf.cell])
            } else {
                let p = c(self.bhp + (h + perf.head) * 0.5);
                let limits = [p.0, f.sat_rs(p).0, f.sat_rv(p).0];
                let q = flow.0.map(f64::abs);
                let mass = (0..3).map(|i| q[i] * f.rho[i]).sum::<f64>();
                mass / voidage(f, limits, q.map(c)).0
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
        let (b, stream) = if self.bhp_limited {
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
        let rate = if self.stopped() {
            mix[0] + mix[1] + mix[2]
        } else {
            voidage(f, self.field, mix)
        };
        rate * fraction - c(self.target)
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
            hi = self.limit;
            if self.rates(props, f, c(hi), None, q).0 > 0. {
                self.bhp_limited = true;
                lo = -self.target;
                hi = 0.;
            }
        } else if self.control == Control::Voidage {
            lo = 1.01325;
        }
        let mut x = (lo + hi) * 0.5;
        let mut iterations = 0;
        let slope = loop {
            let error = self.rates(props, f, D(x, V([1., 0., 0.])), None, q);
            let slope = error.1 .0[0];
            if !error.0.is_finite() || !slope.is_finite() || slope >= 0. {
                return Err(format!("invalid productivity for {}", self.name));
            }
            if error.0.abs() <= 1e-9 || (error.0 / slope).abs() < 1e-12 {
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
            let next = x - error.0 / slope;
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
    pub fn assemble(&mut self, props: &[Props], f: &Fluid, sys: &mut System) -> Result<(), String> {
        let mut q = vec![[c(0.); 3]; self.perf.len()];
        if self.bhp == 0. && !self.stopped() {
            // At startup there is no accepted column. Predict the flows
            // from local densities and flash that column once at the
            // resulting flowing pressures before coupling.
            self.solve(props, f, &mut q)?;
            self.heads(props, f);
        }
        let (x, slope) = self.solve(props, f, &mut q)?;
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
