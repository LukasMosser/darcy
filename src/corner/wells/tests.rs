use super::*;
use crate::corner::{
    equil::{tables::Tables, tests::layers},
    Grid, Reservoir,
};
use crate::fluid::{Hydrocarbon, State};

fn column() -> Reservoir {
    let mut input = layers();
    input.keywords.insert(
        "START".into(),
        vec![vec!["28".into(), "FEB".into(), "2000".into()]],
    );
    Reservoir {
        grid: Grid::build(&input).unwrap(),
        input,
        connections: Vec::new(),
    }
}

#[test]
fn first_date_directional_factors_and_stopped_control() {
    let r = column();
    let path = std::env::temp_dir().join(format!("darcy-schedule-{}.DATA", std::process::id()));
    std::fs::write(
        &path,
        "
SCHEDULE
DRSDT
 0 /
VAPPARS
 .5 0 /
WELSPECS
 'W1' 'FIELD' 1 1 1* 'OIL' /
/
COMPDAT
 'W1' 1 1 1 2 OPEN 1* 1.5 4* X /
/
WCONHIST
 'W1' OPEN ORAT 3*0 /
/
DATES
 1 MAR 2000 00:00:00.001 /
/
UNSUPPORTED
",
    )
    .unwrap();
    let result = read(&path, &r);
    std::fs::remove_file(path).unwrap();
    let interval = result.unwrap();
    assert_eq!(interval.days, 2.);
    assert_eq!(interval.vappars, [0.5, 0.]);
    let w = &interval.wells[0];
    assert!(w.control == Control::Stopped);
    assert_eq!(w.datum, Some(95.));
    assert_eq!(w.cells().collect::<Vec<_>>(), [0, 1]);
    assert!(w.perf.iter().all(|p| p.wi == 1.5));
}

fn well(control: Control) -> Well {
    Well {
        name: "P".into(),
        control,
        datum: Some(95.),
        observed: if control == Control::Voidage {
            [5., 1., 200.]
        } else {
            [0.; 3]
        },
        perf: (0..2)
            .map(|cell| Perf {
                cell,
                depth: 95. + 10. * cell as f64,
                wi: 2.,
                ..Default::default()
            })
            .collect(),
        ..Default::default()
    }
}

fn system() -> System {
    System::new(vec![vec![1], vec![0]])
}

#[test]
fn crossflow_conservation_and_voidage_jacobian() {
    let r = column();
    let tables = Tables::read(&r.input).unwrap();
    let f = &tables.pvt[0];
    let states = [
        State {
            p: 53.,
            sw: 0.2,
            x: 10.,
            phase: Hydrocarbon::Oil,
        },
        State {
            p: 50.,
            sw: 0.35,
            x: 15.,
            phase: Hydrocarbon::Oil,
        },
    ];
    let eval = |s: [State; 2]| s.map(|s| f.eval(s, f64::INFINITY));
    let props = eval(states);
    for mode in [Control::Stopped, Control::Voidage] {
        let mut w = well(mode);
        w.prepare(&props, f, 50., 20., 0.001);
        let mut sys = system();
        w.assemble(&props, f, &mut sys).unwrap();
        if mode == Control::Stopped {
            assert!(sys.rhs[0].0[0] > 0.);
            assert!((sys.rhs[0] + sys.rhs[1]).norm() < 1e-10);
        } else {
            // Observed GOR=40 has free gas. Produced GOR<20 has none.
            let target = 1. + (5. - 0.001 * 200. + 0.01 * 100.) / 0.98;
            assert!((w.target - target).abs() < 1e-12);
            assert!((w.q[0] + w.q[1] - target).abs() < 1e-10);
            assert!(w.perf[1].head > 0.);
        }
        // Compare every block to a perturbation with the same lagged heads.
        for j in 0..2 {
            for col in 0..3 {
                let sample = |delta: f64| {
                    let mut s = states;
                    match col {
                        0 => s[j].p += delta,
                        1 => s[j].sw += delta,
                        _ => s[j].x += delta,
                    }
                    let mut perturbed = system();
                    w.clone().assemble(&eval(s), f, &mut perturbed).unwrap();
                    perturbed.rhs
                };
                let (a, b) = (sample(-1e-5), sample(1e-5));
                for i in 0..2 {
                    let block = &sys.a[sys.index(i, j)];
                    for k in 0..3 {
                        let fd = (b[i].0[k] - a[i].0[k]) / 2e-5;
                        assert!((block.0[k].0[col] - fd).abs() < 1e-7 * (1. + fd.abs()));
                    }
                }
            }
        }
    }
    let mut w = well(Control::Voidage);
    w.observed[1] = 1e7;
    w.prepare(&props, f, 50., 20., 0.001);
    assert!(w.assemble(&props, f, &mut system()).is_err());
}
