use super::*;
use crate::corner::{
    equil::{tables::Tables, tests::layers},
    Grid, Reservoir,
};
use crate::fluid::{Hydrocarbon, State};

mod full_schedule;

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
        assert_eq!(paused.bhp, 70.);
        assert_eq!(paused.perf[1].head, 1.);
        assert!(paused.perf.iter().all(|p| p.q == [0.; 3]));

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
fn water_injector_splits_segment_gas_but_uses_surface_ratios_for_pvt() {
    let mut input = crate::corner::equil::tests::dry_layers();
    // Bo is 1 at Rs = 0 and 2 at Rs = 100, independent of pressure.
    let branch = &mut input.keywords.get_mut("PVTO").unwrap()[1];
    for k in [2, 5] {
        branch[k] = "2".into();
    }
    let tables = Tables::read(&input).unwrap();
    let f = &tables.pvt[0];
    let mut w = well(Control::WaterRate);
    w.bhp = 50.;
    w.target = 1.;
    // The lower connection produces 1 Sm³ of oil with 10 Sm³ of
    // dissolved gas. The upper one returns it and the injected water.
    w.perf[1].q = [1., 0., 10.];
    w.perf[0].q = [-1., -1., -10.];
    w.heads(&[], f);
    // All gas dissolves. The mass is 810 kg per reservoir m³ based
    // on the external water supply's zero solution ratios.
    assert!((w.perf[1].head - 810. * 10. * 9.80665e-5).abs() < 1e-12);
    // The reservoir voidage control still flashes at the stream GOR.
    let v = voidage(f, [50., 40., 0.], w.perf[1].q.map(c));
    assert!((v.0 - 1. / 0.95).abs() < 1e-12);
}

#[test]
fn zero_target_gas_column_uses_accepted_pressures_until_recompletion() {
    let mut r = column();
    // Linear 1/Bg and unit surface gas density give rho = 90 + p.
    for k in [2, 5] {
        r.input.keywords.get_mut("PVTG").unwrap()[1][k] = "0.005".into();
    }
    let tables = Tables::read(&r.input).unwrap();
    let f = &tables.pvt[0];
    let props = [50., 55., 60.].map(|p| {
        let mut v = Props::default();
        v.pressure[0] = c(p);
        v
    });
    let mut old = well(Control::GasRate);
    old.datum = Some(85.);
    old.target = 100.;
    old.bhp = 70.;
    old.perf[0].head = 2.;
    old.perf[1].head = 5.;
    let mut stopped = well(Control::GasRate);
    stopped.datum = old.datum;
    let mut extended = stopped.clone();
    extended.perf.push(Perf {
        cell: 2,
        depth: 115.,
        ..Default::default()
    });

    // Same path: use accepted pressures at datum and connections.
    // Changed path: retain only the datum pressure, including where
    // a new connection was added to an otherwise identical column.
    for (mut w, densities) in [
        (stopped, &[161., 163.5][..]),
        (extended, &[150., 142.5, 147.5][..]),
    ] {
        w.inherit(&old);
        w.prepare(&props, f, 50., 0., 0.);
        let mut head = 0.;
        for (perf, density) in w.perf.iter().zip(densities) {
            head += 10. * 9.80665e-5 * density;
            assert!((perf.head - head).abs() < 1e-12);
        }
        // A further shut-in step uses the newly accepted well column.
        let previous = w.perf[0].head;
        w.bhp = 80.;
        w.prepare(&props, f, 50., 0., 0.);
        let expected = 10. * 9.80665e-5 * (170. + previous * 0.5);
        assert!((w.perf[0].head - expected).abs() < 1e-12);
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
        (Control::Rate(Production::Oil), 0.2, 5.),
        (Control::Rate(Production::Oil), 100., 42.),
        (Control::Rate(Production::Water), 0.25, 5.),
        (Control::Rate(Production::Gas), 2., 5.),
        (Control::Rate(Production::Liquid), 5., 5.),
        (Control::Rate(Production::Reservoir), 5., 5.),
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
        } else if let Control::Rate(basis) = mode {
            let actual = match basis {
                Production::Oil => w.q[0],
                Production::Water => w.q[1],
                Production::Gas => w.q[2],
                Production::Liquid => w.q[0] + w.q[1],
                Production::Reservoir => voidage(f, w.field, w.q.map(c)).0,
            };
            if rate == 100. {
                assert!(w.bhp_limited && actual > 0. && actual < rate);
                assert_eq!(w.bhp, limit);
            } else {
                assert!(!w.bhp_limited);
                assert!((actual - rate).abs() < 1e-8);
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
    w.limit = 1.01325;
    w.prepare(&props, f, 50., 20., 0.001);
    w.assemble(&props, f, &mut system()).unwrap();
    assert!(w.bhp_limited);
    assert_eq!(w.bhp, 1.01325);
    assert!(w.q[1] > 0. && w.q[1] < w.observed[1]);
    // A lower target must release the pressure constraint.
    w.observed = [1., 0., 0.];
    w.prepare(&props, f, 50., 20., 0.001);
    w.assemble(&props, f, &mut system()).unwrap();
    assert!(!w.bhp_limited && w.bhp > w.limit);

    // A low pressure ceiling cannot turn the water injector into a producer
    // even when neither connection supplies water to the well.
    let mut injector = well(Control::WaterRate);
    injector.target = 10.;
    injector.limit = 40.;
    let dry = eval(states.map(|s| State { sw: 0., ..s }));
    injector.prepare(&dry, f, 50., 20., 0.001);
    let mut sys = system();
    injector.assemble(&dry, f, &mut sys).unwrap();
    assert_eq!(injector.bhp, 40.);
    assert_eq!(injector.q, [0.; 3]);
    assert!(sys.rhs.iter().all(|r| r.norm() == 0.));
    assert!(sys.a.iter().all(|b| b.0.iter().all(|v| v.norm() == 0.)));
    // This is an active constraint, not a schedule change. A decrease
    // in cell pressures at the next iterate must restore injection.
    let relaxed = eval(states.map(|s| State {
        p: s.p - 20.,
        sw: 0.,
        ..s
    }));
    injector.assemble(&relaxed, f, &mut sys).unwrap();
    assert!(injector.q[1] < 0.);
    assert!(injector.bhp <= injector.limit);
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
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_gas_water_cycles() {
    let path = ".data/norne/NORNE_ATW2013.DATA";
    let r = Reservoir::read(path).unwrap();
    let schedule = read_schedule(path, &r, 60).unwrap();
    let well_at = |day: u32, name: &str| {
        schedule
            .iter()
            .find(|s| s.days == day as f64)
            .unwrap()
            .wells
            .iter()
            .find(|w| w.name == name)
    };
    // The new heel must precede the original toe. The two completions
    // in (18,49) follow the closest depth from (18,48,15), deep first.
    let producer = well_at(685, "B-1H").unwrap();
    assert_eq!(
        producer.perf.iter().map(|p| p.wi).collect::<Vec<_>>(),
        [
            25.620, 65.351, 206.584, 139.254, 134.824, 99.806, 34.720, 19.976, 51.570, 146.533,
            80.994, 101.426, 305.155, 425.169
        ]
    );
    assert_eq!(producer.datum, Some(producer.perf[6].depth));
    let before = well_at(414, "C-4H").unwrap();
    let stop = well_at(421, "C-4H").unwrap();
    assert_eq!(stop.datum, before.datum);
    assert!(stop.injector() && stop.stopped());
    assert_eq!(
        stop.perf.iter().map(|p| p.wi).collect::<Vec<_>>(),
        [32.828, 3.567, 63.434, 21.727, 106.389]
    );
    assert_eq!(well_at(424, "C-4H").unwrap().target, 2901544.479);
    // The prior SEA setting survives C-1H's temporary gas service.
    let c1 = well_at(439, "C-1H").unwrap();
    assert!(c1.water_injector());
    assert_eq!(c1.sea_concentration(), 1.);
    assert_eq!(c1.target, 7389.18);
    assert_eq!(well_at(441, "C-1H").unwrap().sea_concentration(), 0.);
    assert!(well_at(441, "C-2H").is_none());
    let c2 = well_at(452, "C-2H").unwrap();
    assert_eq!(c2.datum, Some(c2.perf[0].depth));
    assert_eq!(c2.limit, 600.);
    assert_eq!(
        c2.perf.iter().map(|p| p.wi).collect::<Vec<_>>(),
        [21.685, 13.821, 37.344]
    );
    for (day, water, other) in [
        (452, 3301.100, 0.),
        (475, 6975.617, 0.),
        (480, 6197.360, 9255.840),
        (484, 5403.300, 8434.375),
        (502, 6061.889, 0.),
    ] {
        let c2 = well_at(day, "C-2H").unwrap();
        let c4 = well_at(day, "C-4H").unwrap();
        assert_eq!(c2.target, water);
        assert_eq!(c2.sea_concentration(), 1.);
        assert_eq!(c4.water_injector(), other > 0.);
        if other > 0. {
            assert_eq!(c4.target, other);
            assert_eq!(c4.sea_concentration(), 1.);
        } else {
            assert!(c4.control == Control::GasRate);
            assert_eq!(c4.sea_concentration(), 0.);
        }
        assert_eq!(well_at(day, "D-2H").unwrap().stopped(), day == 480);
    }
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

#[test]
fn new_stagnant_leg_does_not_inherit_the_replacement_cells_mixture() {
    let r = column();
    let tables = Tables::read(&r.input).unwrap();
    let f = &tables.pvt[0];
    let state = State {
        p: 50.,
        sw: 0.2,
        x: 10.,
        phase: Hydrocarbon::Oil,
    };
    let props = vec![f.eval(state, f64::INFINITY); 3];
    let mut old = well(Control::GasRate);
    old.datum = Some(85.);
    old.bhp = 50.;
    old.target = 10.;
    let mut stopped = well(Control::GasRate);
    stopped.datum = old.datum;
    stopped.perf[0].cell = 2;
    stopped.inherit(&old);
    stopped.prepare(&props, f, 50., 20., 0.001);
    stopped.perf[0].q = [-1., -2., -3.];
    stopped.perf[1].q = [1., 2., 3.];
    let p = c(stopped.bhp + 0.5 * stopped.perf[0].head);
    let gas_head = 10. * 9.80665e-5 * f.rho[2] * f.gas_pvt(p, c(0.))[0].0;
    // Small signed imbalances from the well solve must not change the
    // stagnant column. Includes both sides of the C-4H head jump.
    for residual in [[3.28e-9, 4.68e-7, -4.80e-7], [-5.87e-8, -5.87e-6, -0.117]] {
        let mut perturbed = stopped.clone();
        perturbed.perf[0].q = [-0.5, -50., -1.5e6];
        perturbed.perf[1].q = [0.5 + residual[0], 50. + residual[1], 1.5e6 + residual[2]];
        perturbed.prepare(&props, f, 50., 20., 0.001);
        assert!((perturbed.perf[0].head - gas_head).abs() < 1e-12);
    }
    stopped.prepare(&props, f, 50., 20., 0.001);
    assert!((stopped.perf[0].head - gas_head).abs() < 1e-12);
    let mut next = well(Control::GasRate);
    next.datum = old.datum;
    next.perf[0].cell = 2;
    next.inherit(&stopped);
    next.prepare(&props, f, 50., 20., 0.001);
    let v = &props[2];
    let mass = (0..3).map(|k| v.mass[k].0 * f.rho[k]).sum::<f64>();
    let holdup = 10. * 9.80665e-5 * mass / volume(v.mass, v.b, v.rs, v.rv).0;
    assert!((holdup - gas_head).abs() > 1e-3);
    assert!((next.perf[0].head - holdup).abs() < 1e-12);
}

#[test]
fn only_a_connected_injector_transition_starts_the_short_step_window() {
    let mut previous = well(Control::WaterRate);
    previous.target = 2.;
    previous.q[1] = -2.;
    let mut next = well(Control::WaterRate);
    assert!(next.starts_injector_stop(&previous));
    assert!(!next.starts_injector_stop(&next));
    next.target = 1.;
    assert!(!next.starts_injector_stop(&previous));
    next.target = 0.;
    next.group_rate = true;
    assert!(!next.starts_injector_stop(&previous));
    previous.q = [0.; 3];
    assert!(!well(Control::GasRate).starts_injector_stop(&previous));
    previous.control = Control::GasRate;
    previous.q[2] = -10.;
    assert!(well(Control::GasRate).starts_injector_stop(&previous));
    assert!(!well(Control::Stopped).starts_injector_stop(&previous));
}

#[test]
fn stopped_well_flow_tracer_boundary_has_separate_source_and_return() {
    use crate::corner::tracer::Tracer;
    let mut w = well(Control::WaterRate);
    w.sea = 1.;
    w.tracers.insert("DYE".into(), 2.);
    w.perf[0].q[1] = 1.;
    w.perf[1].q[1] = -1.;
    let mut props = vec![Props::default(); 2];
    for p in &mut props {
        p.mass[1] = c(1.);
    }
    // Net well rate is zero. Before the transfer, two water units in
    // cell 0 carry one unit of tracer and cell 1 has no tracer.
    for gross in [false, true] {
        let mut t = Tracer::new(2);
        t.flow_tracers = gross;
        t.mass[0] = 1.;
        t.injected = 1.;
        let r = t.advance(1., &[1., 2.], &props, &[], &[w.clone()]).unwrap();
        assert_eq!(r.produced, 0.);
        assert_eq!(r.balance_error, 0.);
        if gross {
            assert_eq!(r.well_injection_rates, [1.]);
            assert_eq!(t.concentration, [0.5, 0.5]);
            assert_eq!(r.crossflow_loss, 0.5);
            assert_eq!(r.injected, 2.);
            assert_eq!(r.inventory, 1.5);
            assert_eq!(r.others["DYE"].inventory, 2.);
            assert_eq!(r.others["DYE"].balance_error, 0.);
        } else {
            assert!(r.others.is_empty());
            assert_eq!(t.concentration, [0.5, 0.25]);
            assert_eq!(r.crossflow_loss, 0.);
            assert_eq!(r.inventory, 1.);
        }
    }
}

#[test]
fn producer_tracer_return_scales_to_the_net_water_stream() {
    let mut w = well(Control::Voidage);
    w.perf[0].q[1] = 5.;
    w.perf[1].q[1] = -3.;
    w.q[1] = 2.;
    assert_eq!(w.tracer_return(&[0.25, 1.]), (0.25, 0.75));
    w.q[1] = 0.005;
    w.perf[1].q[1] = -4.995;
    assert_eq!(w.tracer_return(&[0.25, 1.]), (0., 1.25));
    w.perf[0].q[1] = 0.005;
    w.perf[1].q[1] = 0.;
    assert_eq!(w.tracer_return(&[0.25, 1.]), (0.25, 0.));
}

#[test]
fn stopped_water_injector_retains_liquid_above_circulating_gas() {
    let r = column();
    let tables = Tables::read(&r.input).unwrap();
    let f = &tables.pvt[0];
    let state = State {
        p: 50.,
        sw: 0.2,
        x: 0.6,
        phase: Hydrocarbon::Both,
    };
    let props = vec![f.eval(state, f64::INFINITY); 2];
    let mut w = well(Control::WaterRate);
    w.datum = Some(85.);
    w.bhp = 50.;
    w.perf[0].head = 2.;
    w.perf[1].head = 3.;
    w.perf[0].q = [0., -0.2, -100.];
    w.perf[1].q = [0., 0.2, 100.];
    let mut other = w.clone();
    other.datum = Some(95.);
    w.prepare(&props, f, 50., 10., 0.);
    other.prepare(&props, f, 50., 10., 0.);
    let head = 10. * 9.80665e-5 * f.rho[1] * f.water_pvt(c(51.))[0].0;
    for (a, b) in w.perf.iter().zip(&other.perf) {
        assert!((a.head - b.head - head).abs() < 1e-12);
    }
    // The common head affects the reported datum pressure alone.
    let mut q = [[c(0.); 3]; 2];
    w.solve(&props, f, &mut q).unwrap();
    other.solve(&props, f, &mut q).unwrap();
    assert!((other.bhp - w.bhp - head).abs() < 1e-9);
    for (a, b) in w.perf.iter().zip(&other.perf) {
        for k in 0..3 {
            assert!((a.q[k] - b.q[k]).abs() < 1e-8);
        }
    }
}

#[test]
fn track_follows_a_new_heel_and_breaks_horizontal_ties_from_previous_depth() {
    // Workover adds two heel connections after three older toe connections.
    // At the toe the deeper block is closer to the previous perforation.
    let ij = [[5, 1], [5, 1], [6, 1], [2, 1], [3, 1]];
    let mut perf: Vec<_> = [90., 108., 87., 100., 110.]
        .into_iter()
        .enumerate()
        .map(|(cell, depth)| Perf {
            cell,
            depth,
            ..Default::default()
        })
        .collect();
    schedule::track(&mut perf, [1, 1], |i| ij[i]);
    assert_eq!(
        perf.iter().map(|p| p.cell).collect::<Vec<_>>(),
        [3, 4, 1, 0, 2]
    );
}

#[test]
fn pressure_reference_change_keeps_control_and_restart_slot() {
    let r = column();
    let path = std::env::temp_dir().join(format!("darcy-reference-{}.DATA", std::process::id()));
    let schedule = "
SCHEDULE
WELSPECS
 W FIELD 1 1 1* OIL 7* /
/
COMPDAT
 W 1 1 1 2 OPEN 1* 1 /
/
WCONINJE
 W GAS OPEN RATE 0 1* 600 /
/
DATES
 1 MAR 2000 /
/
WELOPEN
 W SHUT 1 1 1 /
/
WELSPECS
 W FIELD 1 1 105 OIL /
/
DATES
 2 MAR 2000 /
/
";
    let mut order = DeclarationOrder::default();
    order.stop = 2;
    std::fs::write(&path, schedule).unwrap();
    let steps = read_with_order(&path, &r, 2, &mut order).unwrap();
    assert_eq!(order.wells, [("W".to_owned(), "FIELD".to_owned())]);
    assert_eq!(steps[0].wells[0].datum, Some(95.));
    let w = &steps[1].wells[0];
    assert_eq!(w.datum, Some(105.));
    assert_eq!(w.cells().collect::<Vec<_>>(), [1]);
    assert!(w.injector() && w.stopped());
    assert_eq!(w.limit, 600.);
    for changed in [
        "G 1 1 105 OIL",
        "FIELD 1 1 1* OIL",
        "FIELD 1 1 105 GAS",
        "FIELD 1 1 NaN OIL",
    ] {
        std::fs::write(&path, schedule.replace("FIELD 1 1 105 OIL", changed)).unwrap();
        assert!(read_schedule(&path, &r, 2).is_err());
    }
    std::fs::remove_file(path).unwrap();
}

fn compacted_schedule(order: &str, first: &str) -> Result<Vec<Interval>, String> {
    let schedule = format!(
        "SCHEDULE
WELSPECS
 LEG FIELD 1 1 1* OIL /
/
COMPDAT
 LEG {first} OPEN 1* 15 /
 LEG 1 1 2 2 OPEN 1* 12 /
 LEG 1 1 3 3 OPEN 1* 14 /
/
COMPORD
 LEG {order} /
/
WCONHIST
 LEG OPEN RESV 5 0 10 /
/
DATES
 2 JAN 2000 /
/
WELOPEN
 LEG SHUT 3* 1 1 /
/
DATES
 3 JAN 2000 /
/
WELOPEN
 LEG SHUT 1 1 3 /
/
DATES
 4 JAN 2000 /
/
COMPDAT
 LEG 1 1 3 3 OPEN 1* 24 /
/
DATES
 5 JAN 2000 /
/
WELOPEN
 LEG OPEN 3* 1 1 /
/
DATES
 6 JAN 2000 /
/
END"
    );
    let deck = include_str!("../../../tests/corner.DATA")
        .replace("RUNSPEC", "RUNSPEC\nSTART\n 1 JAN 2000 /")
        .replace(
            "MINPV",
            "ACTNUM\n 0 5*1 /\nPORV\n 3*160 50 100 160 /\nMINPV",
        )
        .replace("SCHEDULE\nEND", &schedule);
    let path = std::env::temp_dir().join(format!(
        "darcy-compacted-{}-{order}-{first}.DATA",
        std::process::id()
    ));
    std::fs::write(&path, deck).unwrap();
    let reservoir = Reservoir::read(&path).unwrap();
    let steps = read_schedule(&path, &reservoir, 5);
    std::fs::remove_file(path).unwrap();
    let grid = &reservoir.grid;
    assert_eq!(
        grid.cells.iter().map(|c| c.global).collect::<Vec<_>>(),
        [1, 2, 4, 5]
    );
    assert_eq!(grid.local, [usize::MAX, 0, 1, usize::MAX, 2, 3]);
    assert_eq!((grid.removed, grid.removed_pv), (1, 50.));
    assert_eq!(grid.cells[2].pv, 100.);
    steps
}

#[test]
fn compaction_preserves_declaration_ordinals_and_workover_identity() {
    // Compare complete ordered lists, including depth and WI. The datum belongs
    // to the first declaration even when that leg is shut or last in TRACK.
    let top = (2, 105., 12.);
    let bottom = (4, 115., 14.);
    let revised = (4, 115., 24.);
    let leg = (5, 118., 15.);
    for (mode, initial, reopened) in [
        ("TRACK", [top, bottom, leg], [top, revised, leg]),
        ("INPUT", [leg, top, bottom], [leg, top, revised]),
    ] {
        let steps = compacted_schedule(mode, "2 1 3 3").unwrap();
        let expected: [&[_]; 5] = [&initial, &[top, bottom], &[top], &[top, revised], &reopened];
        assert_eq!(steps.len(), expected.len());
        for (i, (step, want)) in steps.iter().zip(expected).enumerate() {
            assert_eq!(step.wells.len(), 1);
            let well = &step.wells[0];
            assert_eq!(well.name, "LEG");
            assert_eq!(well.datum, Some(118.), "{mode} step {i}");
            // Independent inverse of the asserted ACTNUM/MINPV mapping.
            let actual = well
                .perf
                .iter()
                .map(|p| ([1, 2, 4, 5][p.cell], p.depth, p.wi))
                .collect::<Vec<_>>();
            assert_eq!(actual, want, "{mode} step {i}");
        }
    }
}

#[test]
fn explicit_completions_cannot_alias_neighbors_removed_by_actnum_or_minpv() {
    for first in ["1 1 1 1", "2 1 2 2"] {
        let error =
            compacted_schedule("TRACK", first).expect_err("removed completion was accepted");
        assert!(
            error.contains("inactive completion for LEG"),
            "{first} {error}"
        );
    }
}
