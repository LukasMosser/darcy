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
    pub injected: f64,
    pub rates: Vec<f64>,
    pub reduction: f64,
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
    fn update(&self, x: &mut [f64], rhs: &[f64]) -> Result<f64, String> {
        let n = x.len();
        let mut v = vec![0.; n];
        self.apply(x, &mut v);
        let mut r: Vec<_> = rhs.iter().zip(&v).map(|(b, a)| b - a).collect();
        let shadow = r.clone();
        let norm = dot(&r, &r);
        if norm == 0. {
            return Ok(0.);
        }
        let mut p = r.clone();
        let mut z = vec![0.; n];
        let mut t = vec![0.; n];
        for _ in 0..100 {
            let rho = dot(&shadow, &r);
            self.precondition(&p, &mut z);
            self.apply(&z, &mut v);
            let alpha = rho / dot(&shadow, &v);
            for i in 0..n {
                x[i] += alpha * z[i];
                r[i] -= alpha * v[i];
            }
            let reduction = (dot(&r, &r) / norm).sqrt();
            if reduction <= 1e-2 {
                return Ok(reduction);
            }
            self.precondition(&r, &mut z);
            self.apply(&z, &mut t);
            let omega = dot(&t, &r) / dot(&t, &t);
            for i in 0..n {
                x[i] += omega * z[i];
                r[i] -= omega * t[i];
            }
            let reduction = (dot(&r, &r) / norm).sqrt();
            if reduction <= 1e-2 {
                return Ok(reduction);
            }
            let beta = dot(&shadow, &r) / rho * alpha / omega;
            for i in 0..n {
                p[i] = r[i] + beta * (p[i] - omega * v[i]);
            }
        }
        Err("tracer audit linear solve failed".into())
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(in crate::corner) struct Audit {
    name: String,
    matrix: Matrix,
    x: Vec<f64>,
    mass: Vec<f64>,
    totals: AuditReport,
}

impl Audit {
    pub(in crate::corner) fn new(name: &str, n: usize, faces: &[Face]) -> Self {
        Self {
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
        out.reduction = a.update(&mut self.x, &rhs)?;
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
        let reduction = a.update(&mut x, &b).unwrap();
        assert!(reduction <= 1e-12);
        assert_eq!(x, [2., 1.]);
        assert_eq!(a.update(&mut x, &b).unwrap(), 0.);
    }
}
