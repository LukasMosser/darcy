use super::*;

fn parse(tag: &str, deck: &str) -> Result<Vec<Interval>, String> {
    let mut r = column();
    r.input.keywords.insert(
        "TRACER".into(),
        vec![
            vec!["SEA".into(), "WATER".into()],
            vec!["T".into(), "WAT".into()],
        ],
    );
    let path = std::env::temp_dir().join(format!("darcy-{tag}-{}.DATA", std::process::id()));
    std::fs::write(&path, deck).unwrap();
    let result = read_all_schedule(&path, &r);
    std::fs::remove_file(path).unwrap();
    result
}

#[test]
fn zero_history_voidage_preserves_local_heads_and_balances_crossflow() {
    let deck = "
SCHEDULE
WELSPECS
 P FIELD 1 1 95 OIL /
/
COMPDAT
 P 1 1 1 2 OPEN 1* 2 /
/
WCONHIST
 P OPEN ORAT 3*0 /
 P OPEN RESV 3*0 /
/
DATES
 1 MAR 2000 /
 2 MAR 2000 /
/
WCONHIST
 P OPEN RESV 0 2 0 /
/
DATES
 3 MAR 2000 /
/
END";
    let steps = parse("zero-history-resv", deck).unwrap();
    let tables = Tables::read(&column().input).unwrap();
    let f = &tables.pvt[0];
    let props = [(53., 0.), (50., 1.)].map(|(p, sw)| {
        f.eval(
            State {
                p,
                sw,
                x: 10.,
                phase: Hydrocarbon::Oil,
            },
            f64::INFINITY,
        )
    });
    let mut last = Well::default();
    for step in &steps[..2] {
        let mut w = step.wells[0].clone();
        w.inherit(&last);
        w.prepare(&props, f, 50., 20., 0.);
        let mut sys = system();
        w.assemble(&props, f, &mut sys).unwrap();
        // Oil enters from above. The ten-metre lower leg uses the
        // local water density even after the first oil return.
        assert!((w.perf[1].head - w.perf[0].head - 0.980665).abs() < 1e-12);
        assert!(w.perf[0].q[0] > 0. && w.perf[1].q[0] < 0.);
        assert!((sys.rhs[0] + sys.rhs[1]).norm() < 1e-9);
        assert_eq!(w.q, [0.; 3]);
        assert_eq!(w.restart_controls().2, 5);
        last = w;
    }
    // RESV conversion happens after inheritance. A water-only history
    // target must start a fresh column even though its oil rate is zero.
    let mut resumed = steps[2].wells[0].clone();
    resumed.inherit(&last);
    assert!(!resumed.stopped());
    assert_eq!(resumed.bhp, 0.);
    resumed.prepare(&props, f, 50., 20., 0.);
    assert_eq!(resumed.target, 2.);
}

#[test]
fn input_completion_order_is_local_and_reversible() {
    let deck = "
SCHEDULE
WELSPECS
 A FIELD 1 1 /
 B FIELD 1 1 /
/
COMPDAT
 A 1 1 3 3 OPEN 1* 2 /
 A 1 1 1 1 OPEN 1* 2 /
 B 1 1 3 3 OPEN 1* 2 /
 B 1 1 1 1 OPEN 1* 2 /
/
WCONINJE
 A WATER OPEN RATE 2 /
 B WATER OPEN RATE 2 /
/
COMPORD
 A INPUT /
/
DATES
 1 MAR 2000 /
/
COMPORD
 A TRACK /
/
DATES
 2 MAR 2000 /
/
END";
    let history = parse("compord", deck).unwrap();
    assert_eq!(history[0].wells[0].perf[0].cell, 2);
    assert_eq!(history[0].wells[1].perf[0].cell, 0);
    assert_eq!(history[1].wells[0].perf[0].cell, 0);
    assert!(parse("compord-bad", &deck.replace("INPUT", "UNKNOWN")).is_err());
}

const GROUP_DECK: &str = "
SCHEDULE
GRUPTREE
 WEST INJE /
 EAST INJE /
 INJE FIELD /
/
WELSPECS
 W1 WEST 1 1 /
 W2 WEST 1 1 /
 E EAST 1 1 /
 G WEST 1 1 /
/
COMPDAT
 W1 1 1 1 1 OPEN 1* 2 /
 W2 1 1 2 2 OPEN 1* 2 /
 E 1 1 3 3 OPEN 1* 2 /
 G 1 1 2 2 OPEN 1* 2 /
/
WCONINJE
 W1 WATER OPEN RATE 12 1* 550 /
 W2 WATER OPEN RATE 4 /
 E WATER OPEN RATE 8 /
 G GAS OPEN RATE 50 /
/
GCONINJE
 WEST WATER RATE 8 /
 FIELD WATER RATE 12 /
 INJE GAS RATE 42 /
/
DATES
 1 MAR 2000 /
/
GCONINJE
 FIELD WATER NONE /
 WEST WATER RATE 20 /
/
WCONINJE
 W2 WATER OPEN GRUP 2* 400 /
/
DATES
 2 MAR 2000 /
/
WELOPEN
 W1 STOP /
 G SHUT /
/
DATES
 3 MAR 2000 /
/
WELOPEN
 W1 OPEN /
 G OPEN /
/
WCONINJE
 W1 WATER OPEN GRUP /
/
DATES
 4 MAR 2000 /
/
END";

#[test]
fn group_ceiling_applies_bottom_up_and_respects_phase() {
    let s = parse("group-caps", GROUP_DECK).unwrap();
    let targets = |n: usize| s[n].wells.iter().map(|w| w.target).collect::<Vec<_>>();
    // WEST reduces 12:4 to 6:2. FIELD then reduces the total 16 to 12.
    assert_eq!(targets(0), [4.5, 1.5, 6., 42.]);
    assert_eq!(s[0].wells[0].limit, 550.);
    assert_eq!(s[0].injection_limit("INJE", false), Some(42.));
    assert_eq!(s[1].injection_limit("FIELD", true), None);
    assert_eq!(targets(1), [12., 8., 8., 42.]);
    assert_eq!(s[1].wells[1].limit, 400.);
    assert_eq!(targets(2), [0., 20., 8.]);
    assert!(s[2].wells[0].stopped() && s[2].wells[0].water_injector());
    assert_eq!(s[2].shut_wells, ["G"]);
    assert_eq!(targets(3), [10., 10., 8., 42.]);
}

#[test]
fn injection_capacity_uses_crossflow_then_allocates_remaining_water() {
    use crate::corner::properties::Properties;
    let mut reservoir = column();
    reservoir
        .input
        .keywords
        .insert("SCALECRS".into(), vec![vec!["YES".into()]]);
    let initial = reservoir.initialize().unwrap();
    let laws = Properties::new(&reservoir.input, &reservoir.grid, &initial, [0.; 2]).unwrap();
    let fluid = laws.pvt(0);
    let props = [53., 50., 48.].map(|p| {
        fluid.eval(
            State {
                p,
                sw: 0.35,
                x: 10.,
                phase: Hydrocarbon::Oil,
            },
            f64::INFINITY,
        )
    });
    let deck = "
SCHEDULE
WELSPECS
 I FIELD 1 1 /
 J FIELD 1 1 /
/
COMPDAT
 I 1 1 1 2 OPEN 1* 2 /
 J 1 1 3 3 OPEN 1* 2 /
/
WCONINJE
 I WATER OPEN RATE 20 1* 52 /
 J WATER OPEN RATE 20 1* 90 /
/
GCONINJE
 FIELD WATER RATE 10 /
/
DATES
 1 MAR 2000 /
/
END";
    let s = parse("capacity-crossflow", deck).unwrap();
    let mut wells = s[0].wells.clone();
    for w in &mut wells {
        w.prepare(&props, fluid, 50., 10., 0.);
    }
    let mut estimate = wells[0].clone();
    // Independently solve the pressure-limited injection equation for
    // the first well with the same frozen heads.
    let mut q = vec![[c(0.); 3]; estimate.perf.len()];
    estimate.solve(&props, fluid, &mut q).unwrap();
    assert!(estimate.bhp_limited && estimate.perf[0].q[1] > 0. && estimate.perf[1].q[1] < 0.);
    s[0].rebalance(&mut wells, &props, &laws).unwrap();
    let targets = [wells[0].target, wells[1].target];
    assert!((targets[0] + estimate.q[1]).abs() < 1e-8);
    assert!((targets[0] + targets[1] - 10.).abs() < 1e-10);
    assert!(wells.iter().all(|w| w.q == [0.; 3] && w.bhp == 0.));
    s[0].rebalance(&mut wells, &props, &laws).unwrap();
    assert!((wells[0].target - targets[0]).abs() < 1e-10);
    assert!((wells[1].target - targets[1]).abs() < 1e-10);
}

#[test]
fn group_errors_are_explicit() {
    for (from, to, message) in [
        ("INJE FIELD", "INJE WEST", "cyclic GRUPTREE"),
        (
            "FIELD WATER RATE 12",
            "FIELD WATER RATE -12",
            "negative GCONINJE",
        ),
        ("WEST WATER RATE 20", "WEST WATER NONE", "no GCONINJE"),
        (
            "FIELD WATER RATE 12",
            "FIELD WATER RESV 12",
            "GCONINJE RATE",
        ),
        (
            "FIELD WATER RATE 12",
            "FIELD WATER RATE 12 44",
            "unsupported GCONINJE",
        ),
        ("W1 STOP", "W1 STOP 1 1 1", "status STOP"),
        ("1* 550", "1* 550 50", "unsupported WCONINJE"),
        ("1* 550", "1* 550 1* 14", "unknown VFPINJ"),
    ] {
        let err = parse("group-reject", &GROUP_DECK.replace(from, to)).unwrap_err();
        assert!(err.contains(message), "{err}");
    }
}

#[test]
fn producer_targets_and_group_control_are_unambiguous() {
    let deck = "
SCHEDULE
WELSPECS
 P FIELD 1 1 /
 Q FIELD 1 1 /
/
COMPDAT
 P 1 1 1 1 OPEN 1* 2 /
 Q 1 1 2 2 OPEN 1* 2 /
/
WCONPROD
 P OPEN ORAT 5 /
 Q OPEN GRUP /
/
GCONPROD
 FIELD ORAT 8 /
/
DATES
 1 MAR 2000 /
/
GCONPROD
 FIELD ORAT 3 /
/
DATES
 2 MAR 2000 /
/
END";
    let s = parse("production-group", deck).unwrap();
    assert_eq!(s[0].production_limit("FIELD"), Some((Production::Oil, 8.)));
    assert_eq!(s[0].wells[0].target, 5.);
    assert_eq!(s[0].wells[1].target, 3.);
    assert_eq!(s[1].wells[0].target, 3.);
    assert!(s[1].wells[1].stopped());
    for (from, to) in [
        ("P OPEN ORAT 5", "P OPEN WRAT 1* 5"),
        ("P OPEN ORAT 5", "P OPEN ORAT 5 2* 20"),
        ("FIELD ORAT 8", "FIELD NONE"),
        ("FIELD ORAT 8", "FIELD ORAT 8 10"),
        ("Q OPEN GRUP", "Q OPEN GRUP 2"),
        ("Q OPEN GRUP", "Q OPEN GRUP 5* -2"),
    ] {
        assert!(
            parse("production-group", &deck.replace(from, to)).is_err(),
            "{to}"
        );
    }
}

#[test]
fn stops_reopen_with_the_prior_control_and_passive_tracer_slugs() {
    let deck = "
SCHEDULE
WELSPECS
 I FIELD 1 1 /
 P FIELD 1 1 /
/
COMPDAT
 I 1 1 1 1 OPEN 1* 2 /
 P 1 1 2 3 OPEN 1* 2 /
/
WCONINJE
 I WATER STOP RATE 12 /
/
WCONHIST
 P OPEN RESV 5 0 1 /
/
WTRACER
 I T 1000 /
 I SEA 1 /
/
WTEST
 P 30 PE 1000 1* /
/
RPTRST
 2 /
DATES
 1 MAR 2000 /
/
WELOPEN
 I OPEN /
 P STOP /
/
RPTRST
 0 /
DATES
 2 MAR 2000 /
/
WELOPEN
 P OPEN /
/
WCONINJE
 I GAS OPEN RATE 100 /
/
DATES
 3 MAR 2000 /
/
WCONINJE
 I WATER OPEN RATE 6 /
/
WCONHIST
 P OPEN ORAT 0 0 .1 /
/
DATES
 4 MAR 2000 /
/
WTRACER
 I T 0 /
/
DATES
 5 MAR 2000 /
/
END";
    let s = parse("stop-reopen", deck).unwrap();
    let i = |n: usize| &s[n].wells[0];
    let p = |n: usize| &s[n].wells[1];
    assert!(s[0].restart_requested() && !s[1].restart_requested());
    assert_eq!(
        p(0).test,
        Some(WellTest {
            interval: 30.,
            physical: true,
            economic: true,
            attempts: 1000,
            start: 0.
        })
    );
    assert_eq!(i(0).target, 0.);
    assert_eq!(i(1).target, 12.);
    assert_eq!(i(1).tracer_concentration("T"), 1000.);
    assert_eq!(i(2).tracer_concentration("T"), 0.);
    assert_eq!(i(3).tracer_concentration("T"), 1000.);
    assert_eq!(i(4).tracer_concentration("T"), 0.);
    assert_eq!(i(4).tracer_concentration("SEA"), 1.);
    assert!(p(1).stopped() && p(3).stopped());
    assert_eq!(p(1).cells().count(), 2);
    assert_eq!(p(2).observed, [5., 0., 1.]);
    assert_eq!(p(3).observed, [0.; 3]);
    for (from, to) in [
        ("PE 1000", "PEG 1000"),
        ("P 30 PE", "P -1 PE"),
        (" 2 /\nDATES", " 3 /\nDATES"),
    ] {
        assert!(parse("stop-reopen", &deck.replace(from, to)).is_err());
    }
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_complete_schedule() {
    let path = ".data/norne/NORNE_ATW2013.DATA";
    let reservoir = Reservoir::read(path).unwrap();
    let schedule = read_all_schedule(path, &reservoir).unwrap();
    assert_eq!(schedule.len(), 247);
    let end = schedule.last().unwrap();
    assert_eq!(end.days, 3312.);
    assert_eq!(end.wells.len() + end.shut_wells.len(), 36);
    let at = |day| schedule.iter().find(|x| x.days == day).unwrap();
    assert_eq!(at(2947.).injection_limit("FIELD", true), Some(42000.));
    let rate = |day| {
        at(day)
            .wells
            .iter()
            .filter(|w| w.water_injector())
            .map(|w| w.target)
            .sum::<f64>()
    };
    assert!((rate(2948.) - 42000.).abs() < 1e-8);
    for x in &schedule {
        if let Some(limit) = x.injection_limit("FIELD", true) {
            assert!(rate(x.days) <= limit + 1e-8);
        }
    }
    let f3 = end.wells.iter().find(|w| w.name == "F-3H").unwrap();
    assert!(f3.water_injector() && f3.stopped());
    assert_eq!(f3.limit, 450.);
    assert!(end
        .wells
        .iter()
        .any(|w| w.name == "K-3H" && w.test.is_some()));
    assert_eq!(schedule.iter().filter(|x| x.restart_requested()).count(), 4);
    assert_eq!(
        end.tracer_names().collect::<Vec<_>>(),
        ["2FB", "4FB", "DFB", "HTO", "S36", "SEA", "TFB"]
    );
    for name in end.tracer_names() {
        assert!(
            schedule
                .iter()
                .any(|s| s.wells.iter().any(|w| w.tracer_concentration(name) > 0.)),
            "{name}"
        );
    }
}
