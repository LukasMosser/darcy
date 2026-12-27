//! Optional comparison with the serial Flow 2024.10 tracer update.
//! This second solution never supplies a reservoir source, timestep,
//! checkpoint, or reported physical tracer mass.
use super::{water_flux, Face, Props, Water, Well};

#[derive(Clone, Debug, Default)]
pub struct AuditReport {
    pub produced: f64,
    pub inventory: f64,
    pub lost: f64,
    pub clipped: f64,
    /// Cumulative signed mass added by incomplete linear solves, before clipping.
    pub linear_defect: f64,
    pub injected: f64,
    pub rates: Vec<f64>,
    pub reduction: f64,
    /// Extra ILU refinements if BiCGSTAB stalled on this step.
    pub refinements: usize,
}

#[derive(Clone, Copy, Default)]
struct Entry {
    j: usize,
    a: f64,
    lu: f64,
}

struct Matrix {
    rows: Vec<Vec<Entry>>,
    inverse: Vec<f64>,
}

impl Matrix {
    fn new(n: usize, faces: &[Face]) -> Self {
        // Retain structural zeros in both directions for ILU(0).
        let mut rows: Vec<_> = (0..n)
            .map(|i| {
                vec![Entry {
                    j: i,
                    ..Default::default()
                }]
            })
            .collect();
        for f in faces {
            rows[f.i].push(Entry {
                j: f.j,
                ..Default::default()
            });
            rows[f.j].push(Entry {
                j: f.i,
                ..Default::default()
            });
        }
        for row in &mut rows {
            row.sort_unstable_by_key(|e| e.j);
            row.dedup_by_key(|e| e.j);
        }
        Self {
            rows,
            inverse: vec![0.; n],
        }
    }

    fn add(&mut self, i: usize, j: usize, a: f64) {
        self.rows[i].iter_mut().find(|e| e.j == j).unwrap().a += a;
    }

    fn factor(&mut self) -> Result<(), String> {
        for i in 0..self.rows.len() {
            let (above, rest) = self.rows.split_at_mut(i);
            let row = &mut rest[0];
            for e in row.iter_mut() {
                e.lu = e.a;
            }
            for k in 0..row.len() {
                let j = row[k].j;
                if j == i {
                    if !(row[k].lu.is_finite() && row[k].lu > 0.) {
                        return Err(format!("tracer audit singular pivot at {i}"));
                    }
                    self.inverse[i] = row[k].lu.recip();
                    break;
                }
                row[k].lu *= self.inverse[j];
                let l = row[k].lu;
                if l == 0. {
                    continue;
                }
                for u in &above[j] {
                    if u.j > j && u.lu != 0. {
                        if let Some(v) = row[k + 1..].iter_mut().find(|v| v.j == u.j) {
                            v.lu -= l * u.lu;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        for (r, v) in self.rows.iter().zip(y) {
            *v = r.iter().map(|e| e.a * x[e.j]).sum();
        }
    }

    fn precondition(&self, rhs: &[f64], x: &mut [f64]) {
        for (i, row) in self.rows.iter().enumerate() {
            let mut v = rhs[i];
            for e in row {
                if e.j >= i {
                    break;
                }
                v -= e.lu * x[e.j];
            }
            x[i] = v;
        }
        for (i, row) in self.rows.iter().enumerate().rev() {
            let mut v = x[i];
            for e in row.iter().rev() {
                if e.j <= i {
                    break;
                }
                v -= e.lu * x[e.j];
            }
            x[i] = v * self.inverse[i];
        }
    }

    // Right-preconditioned BiCGSTAB on the change from the previous
    // concentration. Test the residual after each half-step.
    fn update(&self, x: &mut [f64], rhs: &[f64], tolerance: f64) -> Result<(f64, usize), String> {
        self.solve(x, rhs, tolerance, 100)
    }

    fn solve(
        &self,
        x: &mut [f64],
        rhs: &[f64],
        tolerance: f64,
        max_iter: usize,
    ) -> Result<(f64, usize), String> {
        let n = x.len();
        let mut v = vec![0.; n];
        self.apply(x, &mut v);
        let mut r: Vec<_> = rhs.iter().zip(&v).map(|(b, a)| b - a).collect();
        let shadow = r.clone();
        let norm = dot(&r, &r);
        if norm == 0. {
            return Ok((0., 0));
        }
        if !norm.is_finite() {
            return Err("nonfinite tracer audit residual".into());
        }
        let start = x.to_vec();
        let mut p = r.clone();
        let mut z = vec![0.; n];
        let mut t = vec![0.; n];
        for _ in 0..max_iter {
            let rho = dot(&shadow, &r);
            self.precondition(&p, &mut z);
            self.apply(&z, &mut v);
            let alpha = rho / dot(&shadow, &v);
            if !alpha.is_finite() || rho == 0. {
                break;
            }
            for i in 0..n {
                x[i] += alpha * z[i];
                r[i] -= alpha * v[i];
            }
            let reduction = (dot(&r, &r) / norm).sqrt();
            if reduction <= tolerance {
                return Ok((reduction, 0));
            }
            self.precondition(&r, &mut z);
            self.apply(&z, &mut t);
            let omega = dot(&t, &r) / dot(&t, &t);
            if !omega.is_finite() || omega == 0. {
                break;
            }
            for i in 0..n {
                x[i] += omega * z[i];
                r[i] -= omega * t[i];
            }
            let reduction = (dot(&r, &r) / norm).sqrt();
            if reduction <= tolerance {
                return Ok((reduction, 0));
            }
            let beta = dot(&shadow, &r) / rho * alpha / omega;
            for i in 0..n {
                p[i] = r[i] + beta * (p[i] - omega * v[i]);
            }
        }
        // Restart from the original increment equation if BiCGSTAB
        // stalls. For this upwind M-matrix, stationary ILU(0) correction
        // avoids the shadow-residual breakdown. Check the true residual
        // of the increment on each pass, with the original denominator.
        x.copy_from_slice(&start);
        r.copy_from_slice(&shadow);
        let mut correction = vec![0.; n];
        for pass in 1..=256 {
            self.precondition(&r, &mut z);
            for i in 0..n {
                correction[i] += z[i];
            }
            self.apply(&correction, &mut v);
            for i in 0..n {
                r[i] = shadow[i] - v[i];
            }
            let reduction = (dot(&r, &r) / norm).sqrt();
            if reduction <= tolerance {
                for i in 0..n {
                    x[i] += correction[i];
                }
                return Ok((reduction, pass));
            }
        }
        Err(format!(
            "tracer audit failed to reach relative tolerance {tolerance:e}"
        ))
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(in crate::corner) struct Audit {
    name: String,
    matrix: Matrix,
    tolerance: f64,
    x: Vec<f64>,
    mass: Vec<f64>,
    totals: AuditReport,
}

impl Audit {
    pub(in crate::corner) fn new(name: &str, n: usize, faces: &[Face], tolerance: f64) -> Self {
        Self {
            tolerance,
            name: name.into(),
            matrix: Matrix::new(n, faces),
            x: vec![0.; n],
            mass: vec![0.; n],
            totals: AuditReport::default(),
        }
    }

    pub(in crate::corner) fn advance(
        &mut self,
        dt: f64,
        pv: &[f64],
        props: &[Props],
        faces: &[Face],
        wells: &[Well],
    ) -> Result<AuditReport, String> {
        let a = &mut self.matrix;
        let out = &mut self.totals;
        out.rates = vec![0.; wells.len()];
        if out.injected == 0.
            && wells
                .iter()
                .all(|w| w.tracer_source(&self.name, true) == 0.)
        {
            return Ok(out.clone());
        }
        let water: Vec<_> = props
            .iter()
            .zip(pv)
            .map(|(v, &v0)| Water::new(v, v0))
            .collect();
        for (i, row) in a.rows.iter_mut().enumerate() {
            for e in row {
                e.a = if i == e.j { water[i].stock } else { 0. };
            }
        }
        for f in faces {
            let flow = dt * water_flux(f, &water);
            if flow == 0. {
                continue;
            }
            let (i, j) = if flow > 0. { (f.i, f.j) } else { (f.j, f.i) };
            a.add(i, i, flow.abs());
            a.add(j, i, -flow.abs());
        }
        let mut rhs = self.mass.clone();
        for w in wells {
            let source = w.tracer_source(&self.name, true) * dt;
            let gross: f64 = w.perforations().map(|(_, _, q)| (-q[1]).max(0.)).sum();
            out.injected += source;
            for (i, _, q) in w.perforations() {
                if q[1] > 0. {
                    a.add(i, i, q[1] * dt);
                }
                if q[1] < 0. {
                    rhs[i] += source * (-q[1] / gross);
                }
            }
        }
        a.factor()?;
        (out.reduction, out.refinements) = a.update(&mut self.x, &rhs, self.tolerance)?;
        // Each row is already in surface volume per step. Summing A*x-b
        // cancels internal faces and counts both storage and well sinks.
        // Recompute it before clipping instead of using the Krylov norm.
        a.apply(&self.x, &mut self.mass);
        out.linear_defect += self.mass.iter().zip(rhs).map(|(ax, b)| ax - b).sum::<f64>();
        for ((x, m), w) in self.x.iter_mut().zip(&mut self.mass).zip(water) {
            if !x.is_finite() {
                return Err("nonfinite tracer audit".into());
            }
            if *x < 0. {
                out.clipped -= *x * w.stock;
                *x = 0.;
            }
            *m = *x * w.stock;
        }
        out.inventory = self.mass.iter().sum();
        for (rate, w) in out.rates.iter_mut().zip(wells) {
            let (mixed, lost) = w.tracer_return(&self.x);
            *rate = mixed * w.q[1].max(0.);
            out.lost += dt * lost;
            out.produced += dt * *rate;
        }
        Ok(out.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fluid::c;

    #[test]
    fn loose_increment_can_create_mass_without_clipping() {
        // Flow from 1 through 0 to 2. ILU(0) drops the fill from 1 to 2.
        // One unit of tracer starts in cell 1. Each cell ends with one
        // unit of water and both faces carry 0.1 over the step.
        let face = |i, j| Face {
            i,
            j,
            ij: 0,
            ji: 0,
            gravity: 0.,
            trans: 0.1,
            threshold: 0.,
        };
        let faces = [face(1, 0), face(0, 2)];
        let props = [2., 3., 1.].map(|p| {
            let mut v = Props::default();
            v.pressure[1] = c(p);
            v.mob[1] = c(1.);
            v.mass[1] = c(1.);
            v
        });
        let solve = |tol| {
            let mut audit = Audit::new("DYE", 3, &faces, tol);
            audit.totals.injected = 1.;
            audit.mass[1] = 1.;
            audit.x[1] = 1.;
            let report = audit.advance(1., &[1.; 3], &props, &faces, &[]).unwrap();
            assert_eq!(report.clipped, 0.);
            assert!((report.inventory - 1. - report.linear_defect).abs() < 1e-14);
            (report, audit.x)
        };
        let (loose, _) = solve(1e-2);
        assert!(loose.linear_defect > 0.0008 && loose.reduction < 1e-2);
        let (tight, x) = solve(1e-9);
        assert!(tight.linear_defect.abs() < 1e-14);
        for (got, expected) in x.iter().zip([10. / 121., 10. / 11., 1. / 121.]) {
            assert!((got - expected).abs() < 1e-14);
        }
    }

    #[test]
    fn recover_from_orthogonal_shadow_residual_without_accepting_the_partial_update() {
        // Along 1 -> 0 -> 3 -> 2 -> 4 the two missing ILU fill entries
        // leave a nonzero residual orthogonal to the starting pulse.
        let mut a = Matrix::new(5, &[]);
        for i in 0..5 {
            a.add(i, i, 1.);
        }
        for (src, dst) in [(1, 0), (0, 3), (3, 2), (2, 4)] {
            a.rows[dst].push(Entry {
                j: src,
                a: -0.5,
                lu: 0.,
            });
            a.rows[dst].sort_by_key(|e| e.j);
        }
        a.factor().unwrap();
        let mut x = [0.; 5];
        let b = [0., 1., 0., 0., 0.];
        let (reduction, passes) = a.update(&mut x, &b, 1e-9).unwrap();
        assert_eq!((reduction, passes), (0., 3));
        assert_eq!(x, [0.5, 1., 0.125, 0.25, 0.0625]);
    }

    #[test]
    fn solve_increments_from_a_nonzero_state_and_reject_singular_pivots() {
        let mut a = Matrix::new(2, &[]);
        a.add(0, 0, 2.);
        assert!(a.factor().is_err());
        a.add(1, 1, 4.);
        a.rows[1].insert(
            0,
            Entry {
                j: 0,
                a: -1.,
                lu: 0.,
            },
        );
        a.factor().unwrap();
        let mut x = [1., 0.25];
        let b = [4., 2.];
        let (reduction, passes) = a.update(&mut x, &b, 1e-2).unwrap();
        assert_eq!(passes, 0);
        assert!(reduction <= 1e-12);
        assert_eq!(x, [2., 1.]);
        assert_eq!(a.update(&mut x, &b, 1e-2).unwrap(), (0., 0));
        let mut restarted = [1., 0.25];
        assert_eq!(a.solve(&mut restarted, &b, 1e-9, 0).unwrap(), (0., 1));
        assert_eq!(restarted, x);
        assert!(a.update(&mut x, &[f64::NAN, 2.], 1e-9).is_err());
    }
}
