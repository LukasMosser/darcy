//! FIELD analytical water influx. See docs/aquifers.md.
use crate::{
    deck::{Aquifer, AquiferKind, Deck},
    fluid::{c, Props},
    linear::System,
};

/// Net transfer to the reservoir, kept separate from well injection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AquiferReport {
    pub id: usize,
    /// Datum pressure in psia, or zero for a prescribed flux.
    pub pressure: f64,
    /// Last accepted signed rate in STB/day.
    pub rate: f64,
    /// Cumulative signed water influx in STB.
    pub total: f64,
}

struct Contact {
    cell: usize,
    /// Fetkovich fraction or AQUFLUX face area in square feet.
    weight: f64,
    head: f64,
}

enum Law {
    Fetkovich {
        initial: f64,
        storage: f64,
        productivity: f64,
    },
    Flux(f64),
}

pub(crate) struct Boundary {
    law: Law,
    contacts: Vec<Contact>,
    pub accepted: AquiferReport,
    trial_rate: f64,
}

impl Boundary {
    pub fn new(
        d: &Deck,
        source: &Aquifer,
        local: &[usize],
        props: &[Props],
    ) -> Result<Self, String> {
        let id = source.id;
        let mut contacts = Vec::with_capacity(source.connections.len());
        for &(g, weight) in &source.connections {
            let cell = local
                .get(g)
                .copied()
                .filter(|&i| i < props.len())
                .ok_or_else(|| format!("invalid connection to aquifer {id}"))?;
            if !(weight > 0. && weight.is_finite()) {
                return Err(format!("invalid connection weight for aquifer {id}"));
            }
            contacts.push(Contact {
                cell,
                weight,
                head: 0.,
            });
        }
        let area = contacts.iter().map(|x| x.weight).sum::<f64>();
        if !(area > 0. && area.is_finite()) {
            return Err(format!("invalid total area for aquifer {id}"));
        }
        let (law, pressure) = match &source.kind {
            AquiferKind::Flux(changes) => (Law::Flux(changes.get(&0).copied().unwrap_or(0.)), 0.),
            &AquiferKind::Fetkovich {
                depth,
                pressure,
                storage,
                productivity,
            } => {
                let mut equilibrium = 0.;
                for (x, &(g, _)) in contacts.iter_mut().zip(&source.connections) {
                    x.weight /= area;
                    x.head = (d.tops[g] + 0.5 * d.dz[g] - depth) / 144.;
                    let p = &props[x.cell];
                    equilibrium += x.weight * (p.pressure[1].0 - p.rho[1].0 * x.head);
                }
                let initial = pressure.unwrap_or(equilibrium);
                // The analytical tank uses a linearized water FVF at its
                // initial pressure. The cell retains its normal PVTW law.
                let bw = d.pvtw[1] * (1. - d.pvtw[2] * (initial - d.pvtw[0]));
                let rho = d.density[1] / bw;
                if ![initial, rho, storage, productivity]
                    .iter()
                    .all(|&v| v > 0. && v.is_finite())
                {
                    return Err(format!(
                        "invalid pressure, water density, storage or PI for aquifer {id}"
                    ));
                }
                for x in &mut contacts {
                    x.head *= rho;
                }
                (
                    Law::Fetkovich {
                        initial,
                        storage,
                        productivity,
                    },
                    initial,
                )
            }
        };
        Ok(Self {
            law,
            contacts,
            accepted: AquiferReport {
                id,
                pressure,
                rate: 0.,
                total: 0.,
            },
            trial_rate: 0.,
        })
    }

    pub fn set_interval(&mut self, spec: &Aquifer, step: usize) {
        if let AquiferKind::Flux(changes) = &spec.kind {
            if let Some(&flux) = changes.get(&step) {
                self.law = Law::Flux(flux);
            }
        }
    }

    pub fn assemble(&mut self, props: &[Props], sys: &mut System, dt: f64) {
        // Integrate the finite tank over this trial at the implicit
        // reservoir water potential. No accepted quantities change here.
        let conductance = match self.law {
            Law::Fetkovich {
                storage,
                productivity,
                ..
            } => {
                let x = (productivity / storage) * dt;
                if x == 0. {
                    productivity
                } else if x < 1. {
                    productivity * (-(-x).exp_m1() / x)
                } else {
                    -(-x).exp_m1() * (storage / dt)
                }
            }
            Law::Flux(_) => 0.,
        };
        self.trial_rate = 0.;
        for x in &self.contacts {
            let i = x.cell;
            let q = match self.law {
                Law::Fetkovich { .. } => {
                    let delta = c(self.accepted.pressure + x.head) - props[i].pressure[1];
                    delta * (x.weight * conductance)
                }
                Law::Flux(flux) => c(flux * x.weight),
            };
            self.trial_rate += q.0;
            sys.rhs[i].0[1] -= q.0;
            let row = &mut sys.a[sys.diag[i]].0[1];
            *row = *row - q.1;
        }
    }

    pub fn candidate(&self, dt: f64) -> Option<AquiferReport> {
        let total = self.accepted.total + dt * self.trial_rate;
        let pressure = match self.law {
            Law::Fetkovich {
                initial, storage, ..
            } => {
                let p = initial - total / storage;
                if !p.is_finite() || p <= 0. {
                    return None;
                }
                p
            }
            Law::Flux(_) => 0.,
        };
        total.is_finite().then_some(AquiferReport {
            id: self.accepted.id,
            pressure,
            total,
            rate: self.trial_rate,
        })
    }
}

#[test]
fn implicit_boundary_includes_pressure_and_capillary_derivatives() {
    use crate::fluid::{Fluid, State};
    let mut d = crate::deck::read_deck("tests/aquifer.DATA").unwrap();
    d.swof[0][3] = 20.;
    let f = Fluid::new(&d);
    let props = |p, sw| {
        f.eval(
            State {
                p,
                sw,
                ..State::default()
            },
            f64::INFINITY,
        )
    };
    let mut aquifer = Boundary::new(&d, &d.aquifers[0], &[0], &[props(2000., 0.5)]).unwrap();
    let dt = 1e-12;
    let mut sys = System::new(vec![vec![]]);
    aquifer.assemble(&[props(2000., 0.5)], &mut sys, dt);
    let row = sys.a[sys.diag[0]].0[1].0;
    assert!((sys.rhs[0].0[1] + 210. * 0.8).abs() < 1e-11);
    assert!((row[0] - 0.8).abs() < 1e-12);
    assert!((row[1] - 16.).abs() < 1e-12);
    assert_eq!(row[2], 0.);
    assert_eq!(aquifer.accepted.total, 0.);
}

#[test]
fn weighted_contacts_exchange_water_even_at_zero_net_influx() {
    use crate::fluid::{Fluid, State};
    let mut d = crate::deck::read_deck("tests/aquifer.DATA").unwrap();
    d.tops.push(d.tops[0]);
    d.dz.push(d.dz[0]);
    let f = Fluid::new(&d);
    let water = |p| {
        f.eval(
            State {
                p,
                sw: 1.,
                ..Default::default()
            },
            f64::INFINITY,
        )
    };
    let initial = [water(1850.), water(2050.)];
    let close = |x: f64, y: f64| assert!((x - y).abs() <= 1e-13 * (1. + y.abs()), "{x} vs {y}");
    for connections in [vec![(0, 1.), (1, 3.)], vec![(1, 3.), (0, 1.)]] {
        let spec = Aquifer {
            id: 1,
            connections,
            kind: AquiferKind::Fetkovich {
                depth: 5000.,
                pressure: None,
                storage: 100.,
                productivity: 0.8,
            },
        };
        let mut tank = Boundary::new(&d, &spec, &[0, 1], &initial).unwrap();
        let original = tank.accepted;
        assert_eq!(original.pressure, 2000.);
        for x in [1e-14_f64, 0.999, 1., 1.001, 100.] {
            let dt = 125. * x;
            let g = 100. * (-(-x).exp_m1()) / dt;
            for shift in [0., 40., -40.] {
                let mut sys = System::new(vec![vec![], vec![]]);
                tank.assemble(&[water(1850. + shift), water(2050.)], &mut sys, dt);
                for (i, influx) in [(0, (37.5 - shift / 4.) * g), (1, -37.5 * g)] {
                    close(sys.rhs[i].0[1], -influx);
                    close(sys.a[sys.diag[i]].0[1].0[0], g * [0.25, 0.75][i]);
                }
                let trial = tank.candidate(dt).unwrap();
                let net = -shift * g / 4.;
                close(trial.rate, net);
                // Roundoff in the two large opposing flows scales with
                // their gross exchange even when the net is exactly zero.
                let gross = (75. - shift / 4.) * g * dt;
                assert!((trial.total - net * dt).abs() <= 16. * f64::EPSILON * gross);
                close(trial.pressure, 2000. - net * dt / 100.);
                assert_eq!(tank.accepted, original);
            }
        }
    }
}
