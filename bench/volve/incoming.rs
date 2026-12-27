// Benchmark overlay for a private copy of the METRIC solver.
#[cfg(feature = "cuda")]
compile_error!("The Volve oil-entry experiment supports CPU and Apple Metal only.");

impl Model {
    // Probe the incoming-oil limit when a converged water-only state
    // suppresses oil inflow. This is a Newton guess only. Never change old
    // masses, retained wells, or the equations used to accept the step.
    fn incoming_oil_guess(&mut self, old: &[V], dt: f64, opt: &Options) -> usize {
        let mut inflow: std::collections::BTreeMap<usize, [f64; 2]> = Default::default();
        for f in &self.faces {
            let (i, j, sign) = if self.state[f.i].sw == 1. && self.props[f.j].mob[0].0 > 0. {
                (f.i, f.j, -1.)
            } else if self.state[f.j].sw == 1. && self.props[f.i].mob[0].0 > 0. {
                (f.j, f.i, 1.)
            } else {
                continue;
            };
            let (s, a, b) = (self.state[i], &self.props[i], &self.props[j]);
            if old[i].0[0] != 0.
                || old[i].0[2] != 0.
                || self.laws.pvt(i).wet()
                || self.laws.pvt(j).wet()
                || self.state[j].sg() != 0.
                || b.rs.0 >= a.rs.0
                || s.sg() != 0.
                || a.mob[0].0 != 0.
            {
                continue;
            }
            let trial = State {
                phase: Hydrocarbon::Oil,
                x: b.rs.0,
                ..s
            };
            let rho = self.laws.eval(i, trial).rho[0].0;
            let head = (self.state[j].p - s.p) - sign * f.gravity * (rho + b.rho[0].0);
            if head > f.threshold {
                let q = f.trans * b.mob[0].0 * (head - f.threshold);
                let in_i = inflow.entry(i).or_default();
                in_i[0] += q;
                in_i[1] += q * b.rs.0;
            }
        }
        for i in self.wells.iter().flat_map(|w| w.cells()) {
            inflow.remove(&i);
        }
        let mut count = 0;
        for (i, [oil, gas]) in inflow {
            let s = self.state[i];
            let mut trial = State {
                phase: Hydrocarbon::Oil,
                x: gas / oil,
                ..s
            };
            let storage = self.pv[i] * self.laws.pv_mult(i, s.p) * self.laws.eval(i, trial).b[0].0;
            let so = dt * oil / storage;
            if so > opt.cnv && so < 1. && trial.x >= 0. && trial.x < self.laws.rs_sat(i, s.p, so) {
                trial.sw = 1. - so;
                if self.laws.eval(i, trial).mob[0].0 == 0. {
                    self.state[i] = trial;
                    count += 1;
                    if opt.verbose {
                        eprintln!("oil predictor {i} {so:.6e} {:.6}", trial.x);
                    }
                }
            }
        }
        count
    }
}
