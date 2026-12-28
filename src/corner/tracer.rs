//! Passive water-tracer transport on the accepted black-oil water fluxes.
//! The tracer has no effect on the pressure or saturation equations.
pub(super) mod audit;
use super::wells::Well;
use crate::{fluid::Props, model::Face};
use std::collections::BTreeMap;

/// Tracer quantities use the injected concentration unit times standard
/// cubic metres of water. Rates are per day.
#[derive(Clone, Debug, Default)]
pub struct SeaReport {
    /// Non-SEA tracers with a nonzero injected history, indexed by deck name.
    /// Reports for individual secondary tracers always have an empty map.
    pub others: BTreeMap<String, SeaReport>,
    pub inventory: f64,
    pub injected: f64,
    pub produced: f64,
    /// Tracer leaving the reservoir through connections but not reported
    /// as surface production under Flow's gross completion convention.
    pub crossflow_loss: f64,
    pub opening_balance: f64,
    pub well_injection_rates: Vec<f64>,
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
    pub(super) mass: Vec<f64>,
    pub(super) injected: f64,
    pub(super) produced: f64,
    /// Inventory + production - injection already present on external restart.
    /// Preserve the source totals, then audit only newly accumulated error.
    pub(super) opening_balance: f64,
    pub(super) crossflow_loss: f64,
    pub(super) flow_tracers: bool,
    pub(super) others: BTreeMap<String, Tracer>,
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
            return Err("nonfinite water flux in tracer transport".into());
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

    fn solve(&mut self) -> Result<Vec<f64>, String> {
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
                    return Err(format!("invalid tracer water balance at node {i}"));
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
        Err("implicit tracer transport failed to converge".into())
    }
}

impl Tracer {
    pub fn new(n: usize) -> Self {
        Self {
            concentration: vec![0.; n],
            others: BTreeMap::new(),
            gpu_steps: 0,
            max_difference: 0.,
            mass: vec![0.; n],
            injected: 0.,
            produced: 0.,
            opening_balance: 0.,
            crossflow_loss: 0.,
            flow_tracers: false,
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
        // The accepted water fluxes and pore volumes are common to every
        // species. Build the implicit matrix once, then change only the RHS.
        let gross = self.flow_tracers;
        let mut system = None;
        self.advance_all(dt, pv, props, wells, |tracer, sources, _| {
            if system.is_none() {
                system = Some(Self::assemble(dt, pv, props, faces, wells, gross)?);
            }
            tracer.solve(system.as_mut().unwrap(), sources)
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
        let mut system = None;
        let mut assembled = false;
        let mut displaced = false;
        let gross = self.flow_tracers;
        let report = self.advance_all(dt, pv, props, wells, |tracer, sources, secondary| {
            // SEA normally stays resident. Swap the accepted mass only for
            // species that have reached the reservoir, sharing CUDA scratch.
            if secondary {
                device.restore_tracer(&tracer.mass)?;
                displaced = true;
            }
            let values = device.transport(dt, sources, assembled, gross)?;
            assembled = true;
            tracer.gpu_steps += 1;
            if device.metric.as_ref().is_some_and(|m| m.verifying()) {
                // Use the same accepted masses and fluxes in two independent solves.
                if system.is_none() {
                    system = Some(Self::assemble(dt, pv, props, faces, wells, gross)?);
                }
                let reference = tracer.solve(system.as_mut().unwrap(), sources)?;
                for (i, (&a, b)) in values.iter().zip(reference).enumerate() {
                    let err = (a - b).abs() / b.abs().max(1.);
                    if !err.is_finite() || err > 1e-9 {
                        return Err(format!("tracer mismatch at node {i}, GPU {a:e} CPU {b:e}"));
                    }
                    tracer.max_difference = tracer.max_difference.max(err);
                }
            }
            Ok(values)
        })?;
        if displaced {
            device.restore_tracer(&self.mass)?;
        }
        Ok(report)
    }

    fn assemble(
        dt: f64,
        pv: &[f64],
        props: &[Props],
        faces: &[Face],
        wells: &[Well],
        gross: bool,
    ) -> Result<Transport, String> {
        let n = pv.len();
        let mut system = Transport::new(n + wells.len());
        let mut water = Vec::with_capacity(n);
        for (i, (v, &volume)) in props.iter().zip(pv).enumerate() {
            let w = Water::new(v, volume);
            if !w.stock.is_finite() || w.stock < 0. {
                return Err(format!(
                    "invalid water volume in tracer transport at cell {i}"
                ));
            }
            system.diagonal[i] = w.stock;
            water.push(w);
        }
        for f in faces {
            system.transfer(f.i, f.j, dt * water_flux(f, &water))?;
        }
        for (j, well) in wells.iter().enumerate() {
            let node = n + j;
            if !gross {
                system.diagonal[node] = well.q[1].max(0.) * dt;
            }
            for (i, _, q) in well.perforations() {
                // In Flow a returning connection is a sink. Its contents
                // are never re-injected through a different perforation.
                if gross && q[1] > 0. {
                    system.diagonal[i] += q[1] * dt;
                } else {
                    system.transfer(i, node, q[1] * dt)?;
                }
            }
        }
        Ok(system)
    }

    fn solve(&self, system: &mut Transport, sources: &[f64]) -> Result<Vec<f64>, String> {
        let (cells, wells) = system.rhs.split_at_mut(self.mass.len());
        cells.copy_from_slice(&self.mass);
        wells.copy_from_slice(sources);
        system.solve()
    }

    fn advance_all(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        wells: &[Well],
        mut solve: impl FnMut(&mut Self, &[f64], bool) -> Result<Vec<f64>, String>,
    ) -> Result<SeaReport, String> {
        let mut report =
            self.advance_using(dt, pv, props, wells, "SEA", |t, s| solve(t, s, false))?;
        for well in wells {
            for name in well.tracers.keys() {
                if well.tracer_source(name, self.flow_tracers) > 0.
                    && !self.others.contains_key(name)
                {
                    self.others.insert(name.clone(), Self::new(pv.len()));
                }
            }
        }
        // Removing a pulse or closing its injector only cuts off the source.
        // Previously injected mass continues to advect and leave at producers.
        for (name, tracer) in &mut self.others {
            tracer.flow_tracers = self.flow_tracers;
            let r = tracer
                .advance_using(dt, pv, props, wells, name, |t, s| solve(t, s, true))
                .map_err(|e| format!("water tracer {name}: {e}"))?;
            self.max_difference = self.max_difference.max(tracer.max_difference);
            report.others.insert(name.clone(), r);
        }
        Ok(report)
    }

    fn advance_using(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        wells: &[Well],
        name: &str,
        solve: impl FnOnce(&mut Self, &[f64]) -> Result<Vec<f64>, String>,
    ) -> Result<SeaReport, String> {
        let well_injection_rates: Vec<_> = wells
            .iter()
            .map(|w| w.tracer_source(name, self.flow_tracers))
            .collect();
        let sources: Vec<_> = well_injection_rates.iter().map(|rate| rate * dt).collect();
        let amount = sources.iter().sum::<f64>();
        if self.injected == 0. && amount == 0. && self.opening_balance == 0. {
            return Ok(SeaReport {
                well_concentrations: vec![0.; wells.len()],
                well_injection_rates,
                ..SeaReport::default()
            });
        }
        let injection_rate = amount / dt;
        let n = pv.len();
        let mut concentration = solve(self, &sources)?;
        if concentration.len() != n + wells.len()
            || concentration.iter().any(|&x| !x.is_finite() || x < 0.)
        {
            return Err("invalid water tracer concentration".into());
        }
        let mut well_concentrations = concentration.split_off(n);
        if self.flow_tracers {
            // Only the net water stream reaches the surface. Account for
            // the rest separately so the mass audit still covers every sink.
            for (w, c) in wells.iter().zip(&mut well_concentrations) {
                let (mixed, lost) = w.tracer_return(&concentration);
                *c = mixed;
                self.crossflow_loss += dt * lost;
            }
        }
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
        let balance_error = (inventory + self.produced + self.crossflow_loss
            - self.injected
            - self.opening_balance)
            .abs()
            / self.injected.max(1.);
        if !balance_error.is_finite() || balance_error > 1e-9 {
            return Err(format!("tracer component imbalance {balance_error:e}"));
        }
        Ok(SeaReport {
            others: BTreeMap::new(),
            inventory,
            injected: self.injected,
            produced: self.produced,
            crossflow_loss: self.crossflow_loss,
            opening_balance: self.opening_balance,
            well_injection_rates,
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
    fn complementary_tracers_follow_reversing_water_flux() {
        for swap_species in [false, true] {
            for cells in [[0, 1], [1, 0]] {
                reversal(swap_species, cells);
            }
        }
    }

    fn reversal(swap_species: bool, cells: [usize; 2]) {
        let mut f = face();
        f.trans = 1.;
        f.gravity = 0.;
        f.threshold = 0.;

        // Keep the independent balances in physical left/right order.
        let mut mass = [[4., 0.], [0., 4.]];
        if swap_species {
            mass.swap(0, 1);
        }
        let seed = |initial: [f64; 2]| {
            let mut t = Tracer::new(2);
            t.injected = 4.;
            for (i, cell) in cells.into_iter().enumerate() {
                t.mass[cell] = initial[i];
                t.concentration[cell] = initial[i] / 4.;
            }
            t
        };
        let mut sea = seed(mass[0]);
        sea.others.insert("DYE".into(), seed(mass[1]));
        for (up, pressure, stock) in [(0, [11., 10.], [3., 5.]), (1, [10., 11.], [4., 4.])] {
            // Either two-cell permutation is its own inverse. Leave the face
            // orientation fixed so that renumbering also reverses its sign.
            let props = cells.map(|i| water(pressure[i], 1.));
            let pv = cells.map(|i| 2. * stock[i]);
            let report = sea
                .advance(1., &pv, &props, std::slice::from_ref(&f), &[])
                .unwrap();
            let down = 1 - up;
            for ((t, r), m) in [(&sea, &report), (&sea.others["DYE"], &report.others["DYE"])]
                .into_iter()
                .zip(&mut mass)
            {
                // One m³ leaves the upstream cell at its end concentration.
                // The receiving cell retains all incoming tracer.
                let outgoing = m[up] / (stock[up] + 1.);
                m[up] -= outgoing;
                m[down] += outgoing;
                for (i, cell) in cells.into_iter().enumerate() {
                    let c = t.concentration[cell];
                    assert!(c >= 0. && (c - m[i] / stock[i]).abs() < 1e-12);
                    assert!((t.mass[cell] - m[i]).abs() < 1e-12);
                }
                assert!((r.inventory - 4.).abs() < 1e-12);
                assert_eq!((r.injected, r.produced), (4., 0.));
                assert_eq!((r.injection_rate, r.production_rate), (0., 0.));
                assert!(r.balance_error.abs() < 1e-12);
            }
            for cell in cells {
                let sum = sea.concentration[cell] + sea.others["DYE"].concentration[cell];
                assert!((sum - 1.).abs() < 1e-12);
            }
        }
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
