//! Passive seawater transport on the accepted black-oil water fluxes.
//! The tracer has no effect on the pressure or saturation equations.
use super::wells::Well;
use crate::{fluid::Props, model::Face};

/// Tracer quantities use the injected concentration unit times standard
/// cubic metres of water. Rates are per day.
#[derive(Clone, Debug, Default)]
pub struct SeaReport {
    pub inventory: f64,
    pub injected: f64,
    pub produced: f64,
    pub injection_rate: f64,
    pub production_rate: f64,
    pub max_concentration: f64,
    /// Largest absolute concentration change since the previous accepted state.
    pub max_change: f64,
    /// Absolute cumulative imbalance divided by max(1, injected).
    pub balance_error: f64,
    /// Mixed water concentrations in the order of the active wells.
    pub well_concentrations: Vec<f64>,
}

pub(super) struct Tracer {
    pub concentration: Vec<f64>,
    pub gpu_steps: usize,
    pub max_difference: f64,
    // Store the *accepted tracer amount*, since the cell's water volume
    // changes with saturation, pressure, rock compression and PVT.
    mass: Vec<f64>,
    injected: f64,
    produced: f64,
}

// Cache just the four scalar water quantities used repeatedly on faces.
// Props also contains all oil, gas and Jacobian data for each cell.
struct Water {
    pressure: f64,
    density: f64,
    mobility: f64,
    stock: f64,
}

impl Water {
    fn new(v: &Props, pv: f64) -> Self {
        Self {
            pressure: v.pressure[1].0,
            density: v.rho[1].0,
            mobility: v.mob[1].0,
            stock: pv * v.mass[1].0,
        }
    }
}

// Scalar water branch of model::fluxes::<true>. Use the very same head,
// barrier and near-hydrostatic upwind convention. Positive is i to j.
fn water_flux(f: &Face, props: &[Water]) -> f64 {
    let (a, b) = (&props[f.i], &props[f.j]);
    let mut dp = f.metric_drop(a.pressure, b.pressure, a.density, b.density);
    if dp.abs() <= f.threshold {
        return 0.;
    }
    dp -= f.threshold.copysign(dp);
    let from_i = if dp.abs() <= 1e-10 {
        f.i < f.j
    } else {
        dp >= 0.
    };
    let up = if from_i { a } else { b };
    up.mobility * f.trans * dp
}

struct Outflow {
    to: usize,
    water: f64,
    next: usize,
}

/// Backward Euler with donor-cell concentrations. Each node's diagonal
/// is its final water volume plus all outgoing water over the step.
/// A well is a zero-storage node, so even stopped wells can redistribute
/// tracer without creating or destroying it at the surface.
struct Transport {
    diagonal: Vec<f64>,
    rhs: Vec<f64>,
    first: Vec<usize>,
    edges: Vec<Outflow>,
}

impl Transport {
    fn new(n: usize) -> Self {
        Self {
            diagonal: vec![0.; n],
            rhs: vec![0.; n],
            first: vec![usize::MAX; n],
            edges: vec![],
        }
    }

    fn transfer(&mut self, i: usize, j: usize, volume: f64) -> Result<(), String> {
        if volume == 0. {
            return Ok(());
        }
        if !volume.is_finite() {
            return Err("nonfinite water flux in SEA transport".into());
        }
        let (from, to) = if volume > 0. { (i, j) } else { (j, i) };
        self.diagonal[from] += volume.abs();
        self.edges.push(Outflow {
            to,
            water: volume.abs(),
            next: self.first[from],
        });
        self.first[from] = self.edges.len() - 1;
        Ok(())
    }

    fn solve(mut self) -> Result<Vec<f64>, String> {
        // Gauss-Seidel in residual form, starting from zero. Every local
        // correction transfers a nonnegative amount downstream. The sum
        // left on the right hand side bounds the missing tracer inventory.
        // This avoids revisiting the edges of cells outside the plume.
        let mut x = vec![0.; self.rhs.len()];
        let tol = 1e-15 * self.rhs.iter().sum::<f64>();
        // Defer tiny corrections without discarding them. Even if every
        // node defers a correction, their sum stays below 0.1% of tol.
        let floor = tol / (1024. * self.rhs.len() as f64);
        for _ in 0..1024 {
            for (i, xi) in x.iter_mut().enumerate() {
                if self.rhs[i] <= floor {
                    continue;
                }
                let dc = self.rhs[i] / self.diagonal[i];
                if !dc.is_finite() || dc < 0. {
                    return Err(format!("invalid SEA water balance at node {i}"));
                }
                *xi += dc;
                self.rhs[i] = 0.;
                let mut k = self.first[i];
                while k != usize::MAX {
                    let flow = &self.edges[k];
                    self.rhs[flow.to] += flow.water * dc;
                    k = flow.next;
                }
            }
            if self.rhs.iter().sum::<f64>() <= tol {
                return Ok(x);
            }
        }
        Err("implicit SEA transport failed to converge".into())
    }
}

impl Tracer {
    pub fn new(n: usize) -> Self {
        Self {
            concentration: vec![0.; n],
            gpu_steps: 0,
            max_difference: 0.,
            mass: vec![0.; n],
            injected: 0.,
            produced: 0.,
        }
    }

    /// Advance once per accepted substep. The schedule reader verifies
    /// zero initial concentration. Use realized rates, including BHP cuts.
    pub fn advance(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        faces: &[Face],
        wells: &[Well],
    ) -> Result<SeaReport, String> {
        self.advance_using(dt, pv, props, wells, |tracer, sources| {
            tracer.solve(dt, pv, props, faces, wells, sources)
        })
    }

    #[cfg(feature = "cuda")]
    pub fn advance_device(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        faces: &[Face],
        wells: &[Well],
        device: &crate::blackoil::linear::Solver,
    ) -> Result<SeaReport, String> {
        self.advance_using(dt, pv, props, wells, |tracer, sources| {
            let values = device.transport(dt, sources)?;
            tracer.gpu_steps += 1;
            if device.metric.as_ref().is_some_and(|m| m.verifying()) {
                // Use the same accepted masses and fluxes in two independent solves.
                let reference = tracer.solve(dt, pv, props, faces, wells, sources)?;
                for (i, (&a, b)) in values.iter().zip(reference).enumerate() {
                    let err = (a - b).abs() / b.abs().max(1.);
                    if !err.is_finite() || err > 1e-9 {
                        return Err(format!("SEA mismatch at node {i}, GPU {a:e} CPU {b:e}"));
                    }
                    tracer.max_difference = tracer.max_difference.max(err);
                }
            }
            Ok(values)
        })
    }

    fn solve(
        &self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        faces: &[Face],
        wells: &[Well],
        sources: &[f64],
    ) -> Result<Vec<f64>, String> {
        let n = pv.len();
        let mut system = Transport::new(n + wells.len());
        let mut water = Vec::with_capacity(n);
        for (i, (v, &volume)) in props.iter().zip(pv).enumerate() {
            let w = Water::new(v, volume);
            if !w.stock.is_finite() || w.stock < 0. {
                return Err(format!("invalid water volume in SEA transport at cell {i}"));
            }
            system.diagonal[i] = w.stock;
            water.push(w);
        }
        system.rhs[..n].copy_from_slice(&self.mass);
        for f in faces {
            system.transfer(f.i, f.j, dt * water_flux(f, &water))?;
        }
        for (j, well) in wells.iter().enumerate() {
            let node = n + j;
            system.rhs[node] = sources[j];
            system.diagonal[node] = well.q[1].max(0.) * dt;
            for (i, _, q) in well.perforations() {
                system.transfer(i, node, q[1] * dt)?;
            }
        }
        system.solve()
    }

    fn advance_using(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        wells: &[Well],
        solve: impl FnOnce(&mut Self, &[f64]) -> Result<Vec<f64>, String>,
    ) -> Result<SeaReport, String> {
        let sources: Vec<_> = wells
            .iter()
            .map(|w| (-w.q[1]).max(0.) * w.sea_concentration() * dt)
            .collect();
        let amount = sources.iter().sum::<f64>();
        if self.injected == 0. && amount == 0. {
            return Ok(SeaReport {
                well_concentrations: vec![0.; wells.len()],
                ..SeaReport::default()
            });
        }
        let injection_rate = amount / dt;
        let n = pv.len();
        let mut concentration = solve(self, &sources)?;
        if concentration.len() != n + wells.len()
            || concentration.iter().any(|&x| !x.is_finite() || x < 0.)
        {
            return Err("invalid SEA concentration".into());
        }
        let well_concentrations = concentration.split_off(n);
        let production_rate = wells
            .iter()
            .zip(&well_concentrations)
            .map(|(w, c)| w.q[1].max(0.) * c)
            .sum::<f64>();
        let mut inventory = 0.;
        let mut max_concentration: f64 = 0.;
        let mut max_change: f64 = 0.;
        for (i, &c) in concentration.iter().enumerate() {
            self.mass[i] = pv[i] * props[i].mass[1].0 * c;
            inventory += self.mass[i];
            max_concentration = max_concentration.max(c);
            max_change = max_change.max((c - self.concentration[i]).abs());
        }
        self.concentration = concentration;
        self.produced += production_rate * dt;
        self.injected += amount;
        let balance_error =
            (inventory + self.produced - self.injected).abs() / self.injected.max(1.);
        if !balance_error.is_finite() || balance_error > 1e-9 {
            return Err(format!("SEA component imbalance {balance_error:e}"));
        }
        Ok(SeaReport {
            inventory,
            injected: self.injected,
            produced: self.produced,
            injection_rate,
            production_rate,
            max_concentration,
            max_change,
            balance_error,
            well_concentrations,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fluid::c, linear::System, model::fluxes};

    fn face() -> Face {
        Face {
            i: 0,
            j: 1,
            ij: 1,
            ji: 2,
            gravity: 0.001,
            trans: 2.,
            threshold: 1.,
        }
    }

    fn water(p: f64, mob: f64) -> Props {
        let mut v = Props::default();
        v.pressure[1] = c(p);
        v.rho[1] = c(1000.);
        v.mob[1] = c(mob);
        v.mass[1] = c(0.5);
        v
    }

    #[test]
    fn metric_drop_resolves_nearly_balanced_gas_heads() {
        let mut f = face();
        f.gravity = 0.0004;
        let pa = 270.16;
        let pb = 270.;
        let dp = f.metric_drop(pa, pb, 199., 201.);
        // The two large heads round to the same value with the old order.
        assert_eq!(dp, (pa - pb) - 0.16);
        assert!(dp > 0. && dp < 1e-13);
        f.gravity = -f.gravity;
        assert_eq!(f.metric_drop(pb, pa, 201., 199.), -dp);
    }

    #[test]
    fn face_matches_reservoir_water_flux() {
        let mut sys = System::new(vec![vec![1], vec![0]]);
        for p in [9., 10.99999999999, 11., 12., 13., 14.] {
            let props = [water(p, 2.), water(10., 3.)];
            sys.rhs.fill(Default::default());
            fluxes::<true>(&[face()], &props, &mut sys, true);
            let w = props.map(|v| Water::new(&v, 1.));
            assert_eq!(water_flux(&face(), &w), sys.rhs[0].0[1]);
        }
    }

    #[test]
    fn accepted_mass_moves_implicitly_after_shut_in() {
        let mut t = Tracer::new(2);
        t.mass[0] = 3.;
        t.injected = 3.;
        let pv = [8., 10.];
        // Two standard m³ of water move right in half a day.
        let props = [water(14., 2.), water(10., 3.)];
        let s = t.advance(0.5, &pv, &props, &[face()], &[]).unwrap();
        assert_eq!(t.concentration, [0.5, 0.2]);
        assert_eq!(s.max_concentration, 0.5);
        assert_eq!(s.inventory, 3.);
        assert_eq!(s.balance_error, 0.);
        // A blocked face and a volume change preserve both tracer amounts.
        let props = [water(12., 2.), water(10., 3.)];
        t.advance(1., &[10., 8.], &props, &[face()], &[]).unwrap();
        assert_eq!(t.concentration, [0.4, 0.25]);
    }

    #[test]
    fn injection_mixes_with_crossflow_and_production() {
        // Two cells, an injector and a producer. Inject 3 with C=1.
        // The injector draws 1 from cell 0 and returns 4 to cell 1.
        let mut t = Transport::new(4);
        t.diagonal.copy_from_slice(&[5., 2., 0., 3.]);
        t.rhs.copy_from_slice(&[3., 0., 3., 0.]);
        t.transfer(0, 2, 1.).unwrap();
        t.transfer(1, 2, -4.).unwrap();
        t.transfer(1, 3, 3.).unwrap();
        let x = t.solve().unwrap();
        for (actual, expected) in x.iter().zip([0.5, 0.7, 0.875, 0.7]) {
            assert!((actual - expected).abs() < 1e-14);
        }
        assert!((5. * x[0] + 2. * x[1] + 3. * x[3] - 6.).abs() < 1e-14);
    }

    #[test]
    fn stopped_well_cycle_and_dry_cell() {
        // One unit circulates through a stopped well (node 2), back
        // through a face. There is no surface sink and no flow at node 3.
        let mut t = Transport::new(4);
        t.diagonal.copy_from_slice(&[1., 1., 0., 0.]);
        t.rhs[0] = 1.;
        t.transfer(0, 2, 1.).unwrap();
        t.transfer(1, 2, -1.).unwrap();
        t.transfer(1, 0, 1.).unwrap();
        let x = t.solve().unwrap();
        assert!((x[0] - 2. / 3.).abs() < 1e-13);
        assert!((x[1] - 1. / 3.).abs() < 1e-13);
        assert_eq!(x[0], x[2]);
        assert_eq!(x[3], 0.);
        let mut dry = Transport::new(1);
        dry.rhs[0] = 1.;
        assert!(dry.solve().is_err());
    }
}
