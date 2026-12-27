//! METRIC well data exchanged once per timestep attempt and on acceptance.
//! The device keeps the local Newton root and its derivatives between kernels.
use super::{Control, Well};

// Layout shared with cuda/metric_wells.cuh. Positive mode is the injected
// component index, zero is stopped crossflow, -1 is a RESV history
// producer, and -2 through -6 are direct production targets.
#[repr(C)]
pub(crate) struct MetricWell {
    begin: i32,
    end: i32,
    mode: i32,
    limited: i32,
    target: f64,
    limit: f64,
    datum: f64,
    bhp: f64,
    field: [f64; 3],
    q: [f64; 3],
    root: f64,
    slope: f64,
}

#[repr(C)]
pub(crate) struct MetricPerf {
    cell: i32,
    pad: i32,
    wi: f64,
    depth: f64,
    head: f64,
    q: [f64; 3],
    partial: [f64; 3],
}

const _: () = assert!(std::mem::size_of::<MetricWell>() == 112);
const _: () = assert!(std::mem::size_of::<MetricPerf>() == 80);

#[derive(Default)]
pub(crate) struct Packed {
    pub wells: Vec<MetricWell>,
    pub perfs: Vec<MetricPerf>,
}

fn index(n: usize) -> Result<i32, String> {
    i32::try_from(n).map_err(|_| "METRIC well index exceeds i32".to_owned())
}

impl Packed {
    pub fn pack(&mut self, wells: &[Well]) -> Result<(), String> {
        self.wells.clear();
        self.perfs.clear();
        for w in wells {
            let mode = match w.equation() {
                Control::Voidage => -1,
                Control::Rate(basis) => basis as i32,
                Control::Stopped => 0,
                Control::WaterRate => 1,
                Control::GasRate => 2,
                Control::Unspecified | Control::GroupProducer => {
                    return Err(format!("missing control for {}", w.name))
                }
            };
            if w.shut || w.perf.is_empty() {
                return Err(format!("expected flowing completions for {}", w.name));
            }
            let begin = index(self.perfs.len())?;
            for p in &w.perf {
                self.perfs.push(MetricPerf {
                    cell: index(p.cell)?,
                    pad: 0,
                    wi: p.wi,
                    depth: p.depth,
                    head: p.head,
                    q: p.q,
                    partial: [0.; 3],
                });
            }
            self.wells.push(MetricWell {
                begin,
                end: index(self.perfs.len())?,
                mode,
                limited: 0,
                target: w.target,
                limit: w.limit,
                datum: w
                    .datum
                    .ok_or_else(|| format!("missing datum for {}", w.name))?,
                bhp: w.bhp,
                field: w.field,
                q: w.q,
                root: 0.,
                slope: 0.,
            });
        }
        Ok(())
    }

    fn validate(&self, wells: &[Well]) -> Result<(), String> {
        if wells.len() != self.wells.len() {
            return Err("CUDA well count changed".into());
        }
        let mut offset = 0;
        for (w, d) in wells.iter().zip(&self.wells) {
            let end = offset + w.perf.len();
            if d.begin as usize != offset
                || d.end as usize != end
                || end > self.perfs.len()
                || !matches!(d.limited, 0 | 1)
                || !d.bhp.is_finite()
                || !d.q.iter().all(|v| v.is_finite())
                || w.perf.iter().zip(&self.perfs[offset..end]).any(|(p, v)| {
                    p.cell != v.cell as usize
                        || !v.head.is_finite()
                        || !v.q.iter().all(|x| x.is_finite())
                })
            {
                return Err(format!("invalid CUDA well result for {}", w.name));
            }
            offset = end;
        }
        Ok(())
    }

    pub fn unpack(&self, wells: &mut [Well]) -> Result<(), String> {
        self.validate(wells)?;
        for (w, d) in wells.iter_mut().zip(&self.wells) {
            w.bhp = d.bhp;
            w.bhp_limited = d.limited != 0;
            w.q = d.q;
            for (p, v) in w.perf.iter_mut().zip(&self.perfs[d.begin as usize..]) {
                p.head = v.head;
                p.q = v.q;
            }
        }
        Ok(())
    }

    /// Compare against a separately solved Rust system at the same iterate.
    /// Near zero crossflow use an absolute tolerance in bar or Sm³/day.
    pub fn check(&self, wells: &[Well]) -> Result<f64, String> {
        self.validate(wells)?;
        let mut maximum: f64 = 0.;
        for (w, d) in wells.iter().zip(&self.wells) {
            if (d.limited != 0) != w.bhp_limited {
                return Err(format!("CUDA BHP limit mismatch for {}", w.name));
            }
            let mut compare = |label: &str, cpu: f64, gpu: f64| -> Result<(), String> {
                let e = (gpu - cpu).abs() / cpu.abs().max(1.);
                if !e.is_finite() || e > 1e-6 {
                    return Err(format!(
                        "CUDA {} {label} mismatch {e:e}, GPU {gpu:e} CPU {cpu:e}",
                        w.name
                    ));
                }
                maximum = maximum.max(e);
                Ok(())
            };
            compare("BHP", w.bhp, d.bhp)?;
            for k in 0..3 {
                compare("well rate", w.q[k], d.q[k])?;
            }
            for (p, v) in w.perf.iter().zip(&self.perfs[d.begin as usize..]) {
                compare("head", p.head, v.head)?;
                for k in 0..3 {
                    compare("completion rate", p.q[k], v.q[k])?;
                }
            }
        }
        Ok(maximum)
    }
}
