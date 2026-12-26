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
WCONINJE
 'W1' GAS 1* RATE 230 1* 80 /
/
DATES
 2 MAR 2000 /
 3 MAR 2000 /
/
WELSPECS
 'W2' FIELD 1 1 1* OIL /
/
COMPDAT
 'W2' 1 1 3 3 OPEN 1* 0.8 4* Y /
/
WCONHIST
 'W2' OPEN RESV 5 0 10 /
/
WCONINJE
 'W1' GAS OPEN RATE 300 1* 90 /
/
RPTSCHED
 3*0 /
DATES
 5 MAR 2000 /
/
UNSUPPORTED
",
    )
    .unwrap();
    assert!(read_schedule(&path, &r, 0).is_err());
    assert!(read_schedule(&path, &r, 5).is_err());
    let result = read_schedule(&path, &r, 4);
    std::fs::remove_file(path).unwrap();
    let schedule = result.unwrap();
    assert_eq!(
        schedule.iter().map(|s| s.days).collect::<Vec<_>>(),
        [2., 3., 4., 6.]
    );
    let interval = &schedule[0];
    assert_eq!(interval.days, 2.);
    assert_eq!(interval.vappars, [0.5, 0.]);
    let w = &interval.wells[0];
    assert!(w.control == Control::Stopped);
    assert_eq!(w.datum, Some(95.));
    assert_eq!(w.cells().collect::<Vec<_>>(), [0, 1]);
    assert!(w.perf.iter().all(|p| p.wi == 1.5));
    for interval in &schedule[1..3] {
        assert_eq!(interval.wells.len(), 1);
        let w = &interval.wells[0];
        assert!(w.injector());
        assert_eq!(w.target, 230.);
        assert_eq!(w.limit, 80.);
    }
    assert_eq!(schedule[3].wells.len(), 2);
    let mut previous = schedule[2].wells[0].clone();
    previous.bhp = 60.;
    previous.perf[1].q[2] = -100.;
    let mut updated = schedule[3].wells[0].clone();
    updated.inherit(&previous);
    assert_eq!(updated.bhp, 60.);
    assert_eq!(updated.perf[1].q[2], -100.);
    assert_eq!(updated.target, 300.);
    assert_eq!(updated.limit, 90.);
    let mut stopped = w.clone();
    stopped.inherit(&previous);
    assert_eq!(stopped.bhp, 0.);
    assert_eq!(stopped.perf[1].q[2], 0.);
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
fn injector_restarts_with_a_fresh_column_after_zero_target() {
    for phase in [Control::GasRate, Control::WaterRate] {
        let mut start = well(phase);
        start.target = 10.;
        start.bhp = 70.;
        start.perf[1].head = 1.;
        start.perf[1].q[1] = -5.;

        let mut paused = well(phase);
        paused.inherit(&start);
        assert!(paused.injector() && paused.stopped());
        assert_eq!(paused.bhp, 0.);
        assert_eq!(paused.perf[1].head, 0.);

        // A stopped well can exchange water internally even though
        // the net surface flow is zero. Never treat that flow as feed.
        paused.bhp = 65.;
        paused.perf[0].q[1] = 3.;
        paused.perf[1].q[1] = -3.;
        let mut resumed = well(phase);
        resumed.target = 20.;
        resumed.inherit(&paused);
        assert!(!resumed.stopped());
        assert_eq!(resumed.bhp, 0.);
        assert!(resumed.perf.iter().all(|p| p.q == [0.; 3]));

        // Between two positive rate targets the column is compatible.
        resumed.inherit(&start);
        assert_eq!(resumed.bhp, 70.);
        assert_eq!(resumed.perf[1].q[1], -5.);
        assert_eq!(resumed.target, 20.);
    }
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
    for (mode, rate, limit) in [
        (Control::Stopped, 0., 0.),
        (Control::Voidage, 0., 0.),
        (Control::GasRate, 10., 100.),
        (Control::GasRate, 1000., 100.),
        (Control::GasRate, 1e4, 55.),
        (Control::WaterRate, 0., 100.),
        (Control::GasRate, 0., 100.),
        (Control::WaterRate, 1., 100.),
        (Control::WaterRate, 10., 100.),
        (Control::WaterRate, 1e4, 55.),
    ] {
        let mut w = well(mode);
        w.target = rate;
        w.limit = limit;
        w.prepare(&props, f, 50., 20., 0.001);
        let mut sys = system();
        w.assemble(&props, f, &mut sys).unwrap();
        if w.stopped() {
            assert!(sys.rhs[0].0[0] > 0.);
            assert!((sys.rhs[0] + sys.rhs[1]).norm() < 1e-10);
            assert_eq!(w.q, [0.; 3]);
        } else if w.injector() {
            let k = if w.water_injector() { 1 } else { 2 };
            assert!(w.q[0].abs() < 1e-9 && w.q[3 - k].abs() < 1e-9);
            assert!(w.q[k] < 0.);
            assert!(w.bhp <= limit);
            if rate == 1e4 {
                assert!(w.bhp_limited);
                assert_eq!(w.bhp, 55.);
                assert!(-w.q[k] < rate);
            } else {
                assert!(!w.bhp_limited);
                assert!((w.q[k] + rate).abs() < 1e-8);
            }
            if (rate == 10. && k == 2) || rate == 1. {
                assert!(w.perf[0].q[0] > 0. && w.perf[1].q[0] < 0.);
            }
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

    // A low pressure ceiling cannot turn the water injector into a producer
    // even when neither connection supplies water to the well.
    let mut injector = well(Control::WaterRate);
    injector.target = 10.;
    injector.limit = 40.;
    let dry = eval(states.map(|s| State { sw: 0., ..s }));
    injector.prepare(&dry, f, 50., 20., 0.001);
    assert!(injector.assemble(&dry, f, &mut system()).is_err());
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_workovers() {
    let path = ".data/norne/NORNE_ATW2013.DATA";
    let r = Reservoir::read(path).unwrap();
    let schedule = read_schedule(path, &r, 34).unwrap();
    let steps = &schedule[..19];
    assert_eq!(steps[18].days, 252.);
    for (well, shut, reopen, factors) in [
        ("B-4H", 7, 10, &[181.797, 200.684, 60.756][..]),
        (
            "D-4H",
            12,
            15,
            &[8.764, 56.214, 40.444, 15.490, 4.053, 79.572, 39.948][..],
        ),
    ] {
        for step in &steps[shut..reopen] {
            assert_eq!(step.shut_wells, [well]);
            assert!(!step.wells.iter().any(|w| w.name == well));
        }
        for step in &steps[reopen..] {
            let w = step.wells.iter().find(|w| w.name == well).unwrap();
            assert!(w.control == Control::Voidage);
            assert_eq!(w.perf.iter().map(|p| p.wi).collect::<Vec<_>>(), factors);
        }
    }
    for step in &steps[16..] {
        assert_eq!(step.shut_wells, ["C-1H"]);
        assert_eq!(step.wells.len(), 6);
        assert_eq!(step.wells.iter().flat_map(Well::cells).count(), 37);
    }
    let gas = steps[16].wells.iter().find(|w| w.name == "C-4H").unwrap();
    assert_eq!(gas.limit, 6895.);
    assert_eq!(gas.target, 3733812.);

    let c1 = |idx: usize| {
        schedule[idx]
            .wells
            .iter()
            .find(|w| w.name == "C-1H")
            .unwrap()
    };
    let injector = c1(19);
    assert_eq!(schedule[19].days, 268.);
    assert!(injector.water_injector());
    assert_eq!(injector.target, 4916.931);
    assert_eq!(injector.limit, 600.);
    assert_eq!(
        injector.perf.iter().map(|p| p.wi).collect::<Vec<_>>(),
        [45.862, 21.971, 198.117, 361.866]
    );
    assert_eq!(c1(20).target, 6957.5);
    assert_eq!(schedule[24].days, 326.);
    let reopened = schedule[24]
        .wells
        .iter()
        .find(|w| w.name == "E-3H")
        .unwrap();
    assert_eq!(reopened.perf.len(), 7);
    assert_eq!(reopened.perf[0].wi, 3.904);
    assert!(reopened.perf.windows(2).all(|p| p[0].depth < p[1].depth));
    for idx in 19..=24 {
        assert_eq!(c1(idx).sea_concentration(), 1.);
    }
    assert_eq!(schedule[26].days, 341.);
    assert!(c1(25).control == Control::GasRate);
    assert_eq!(c1(25).sea_concentration(), 0.);
    let pause = &schedule[27];
    assert_eq!(pause.days, 345.);
    assert_eq!(pause.shut_wells, ["C-4H"]);
    assert_eq!(pause.wells.len(), 7);
    assert!(pause.wells.iter().all(Well::stopped));
    assert!(c1(27).injector());
    let resumed = &schedule[28];
    assert_eq!(resumed.days, 360.);
    assert!(resumed.shut_wells.is_empty());
    assert!(resumed.wells.iter().all(|w| !w.stopped()));
    assert_eq!(c1(28).target, 543718.785);
    let c4 = resumed.wells.iter().find(|w| w.name == "C-4H").unwrap();
    assert!(c4.control == Control::GasRate);
    assert_eq!(c4.target, 1991812.448);
    assert_eq!(c4.datum, gas.datum);
    assert_eq!(
        c4.perf.iter().map(|p| p.wi).collect::<Vec<_>>(),
        [15.596, 106.389]
    );
    assert_eq!(schedule[33].days, 439.);
    assert_eq!(c1(33).sea_concentration(), 1.);
}

#[test]
fn water_tracer_controls_and_profile_validation() {
    let mut r = column();
    let path = std::env::temp_dir().join(format!("darcy-wtracer-{}.DATA", std::process::id()));
    let deck = "
SCHEDULE
WELSPECS
 I FIELD 1 1 1* WATER /
/
COMPDAT
 I 1 1 1 2 OPEN 1* 2 /
/
WCONINJE
 I WATER 1* RATE 8 /
/
WTRACER
 I SEA 0.25 1* /
/
DATES
 1 MAR 2000 /
/
WTRACER
 I SEA 0 /
/
DATES
 2 MAR 2000 /
/
END";
    std::fs::write(&path, deck).unwrap();
    assert!(read_schedule(&path, &r, 2).is_err());
    r.input
        .keywords
        .insert("TRACER".into(), vec![vec!["SEA".into(), "WAT".into()]]);
    let steps = read_schedule(&path, &r, 2).unwrap();
    assert_eq!(steps[0].wells[0].limit, 6895.);
    assert_eq!(steps[0].wells[0].sea_concentration(), 0.25);
    assert_eq!(steps[1].wells[0].sea_concentration(), 0.);
    for profile in ["10 .01 100 0", "10 0 1 0", "10 0 100"] {
        r.input.keywords.insert(
            "TVDPFSEA".into(),
            vec![profile.split_whitespace().map(str::to_owned).collect()],
        );
        assert!(read_schedule(&path, &r, 2).is_err());
    }
    r.input.keywords.remove("TVDPFSEA");
    for (text, value) in [
        ("WATER 1* RATE 8", "WATER 1* RATE -8"),
        ("WATER 1* RATE 8", "WATER 1* RATE 8 1* 0"),
        ("WATER 1* RATE 8", "WATER 1* BHP 8"),
        ("SEA 0.25 1*", "HTO 0.25"),
        ("SEA 0.25 1*", "SEA -1"),
        ("SEA 0.25 1*", "SEA 0.25 1"),
    ] {
        std::fs::write(&path, deck.replace(text, value)).unwrap();
        assert!(read_schedule(&path, &r, 2).is_err(), "{value}");
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn shut_well_and_connection_edits_are_independent() {
    let r = column();
    let path = std::env::temp_dir().join(format!("darcy-welopen-{}.DATA", std::process::id()));
    let deck = "
SCHEDULE
WELSPECS
 P FIELD 1 1 1* OIL /
/
COMPDAT
 P 1 1 1 3 OPEN 1* 1.5 /
/
WCONHIST
 P OPEN ORAT 3*0 /
/
DATES
 1 MAR 2000 /
/
WCONPROD
 P SHUT 15* /
/
WRFTPLT
 P YES YES 1* /
/
DATES
 2 MAR 2000 /
/
WELOPEN
 P OPEN 5* /
 P SHUT 0 0 2 2* /
/
DATES
 3 MAR 2000 /
/
WELOPEN
 P OPEN 3* 2 2 /
 P SHUT 3* 3 3 /
/
DATES
 4 MAR 2000 /
/
WELOPEN
 P SHUT 0 0 0 2* /
/
DATES
 5 MAR 2000 /
/
COMPDAT
 P 1 1 2 2 OPEN 1* 2.5 /
/
WCONHIST
 P OPEN RESV 5 0 10 /
/
DATES
 6 MAR 2000 /
/
WCONINJE
 P WATER SHUT RATE 0.001 1* 600 /
/
DATES
 7 MAR 2000 /
/
WELOPEN
 P OPEN /
/
DATES
 8 MAR 2000 /
/
END";
    std::fs::write(&path, deck).unwrap();
    let steps = read_schedule(&path, &r, 8).unwrap();
    let injector = &steps[7].wells[0];
    assert!(injector.water_injector());
    assert_eq!(injector.target, 0.001);
    assert_eq!(injector.limit, 600.);
    std::fs::remove_file(path).unwrap();
    for index in [1, 4, 6] {
        assert!(steps[index].wells.is_empty());
        assert_eq!(steps[index].shut_wells, ["P"]);
    }
    let cells = |i: usize| steps[i].wells[0].cells().collect::<Vec<_>>();
    assert_eq!(cells(0), [0, 1, 2]);
    assert!(steps[2].wells[0].control == Control::Stopped);
    assert_eq!(cells(2), [0, 2]);
    assert_eq!(cells(3), [0, 1]);
    assert_eq!(cells(5), [1]);
    let reopened = &steps[5].wells[0];
    assert!(reopened.control == Control::Voidage);
    assert_eq!(reopened.perf[0].wi, 2.5);
    assert_eq!(reopened.datum, Some(95.));
    assert_eq!(steps[0].wells[0].perf[1].wi, 1.5);
}
