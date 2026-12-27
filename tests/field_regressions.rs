//! Live FIELD checks complementary to the full Flow summary comparisons.
use darcy::{
    deck::{read_deck, Tuning},
    simulate, Options,
};

#[test]
fn failed_newton_step_cannot_emit_a_report_at_the_minimum_step() {
    let mut deck = read_deck("tests/small.DATA").unwrap();
    deck.tuning = Some(Tuning {
        initial_dt: 10.,
        min_dt: 10.,
        max_dt: 10.,
        max_newton: 1,
        ..Default::default()
    });
    let err = simulate(&deck, &Options::default(), |_| panic!("unconverged report")).unwrap_err();
    assert!(
        err.contains("failed to converge at day 0.00000000 (report 1)"),
        "{err}"
    );
    // Changing the iteration budget must not require looser tolerances.
    deck.tuning.as_mut().unwrap().max_newton = 48;
    let mut reports = vec![];
    let stats = simulate(&deck, &Options::default(), |r| reports.push(r)).unwrap();
    assert_eq!(stats.accepted, 6);
    assert_eq!(stats.rejected, 0);
    assert_eq!(reports.len(), 6);
    assert_eq!(reports[5].day, 60.);
    assert!((reports[5].injected[2] - 27000.).abs() < 1e-6);
}

#[test]
#[ignore = "run python3 bench/egg/prepare.py and use --release"]
fn egg_replay_passes_the_day_120_newton_failure() {
    let mut deck = read_deck(".data/egg/EGG_FIELD.DATA").unwrap();
    assert_eq!(deck.tstep, vec![30.; 120]);
    assert!(deck.controls.is_empty());
    // Reproduce the numerical step boundaries from the archived Flow log.
    // The original 12-iteration limit exhausted the budget at report 8.
    deck.tstep.splice(0..1, [1., 3., 9., 17.]);
    let tuning = deck.tuning.as_mut().unwrap();
    tuning.initial_dt = 30.;
    tuning.min_dt = 30.;
    tuning.max_newton = 48;
    let mut reports = vec![];
    let stats = simulate(&deck, &Options::default(), |r| reports.push(r)).unwrap();
    assert_eq!(stats.active, 18553);
    assert_eq!(stats.accepted, 123);
    assert_eq!(stats.rejected, 0);
    assert_eq!(reports.len(), 123);
    assert_eq!(reports[6].day, 120.);
    assert_eq!(reports[7].day, 150.);
    assert!(reports[7].produced[0] > reports[6].produced[0]);
    let end = reports.last().unwrap();
    assert_eq!(end.day, 3600.);
    // FIELD replay totals in STB from results/egg/cpu-replay.csv.
    for (actual, expected) in [
        (end.produced[0], 3_162_544.37),
        (end.produced[1], 11_126_003.37),
        (end.injected[1], 14_288_841.66),
    ] {
        assert!((actual / expected - 1.).abs() < 1e-5);
    }
    assert!(stats.inventory_error.iter().all(|v| v.abs() < 1e-6));
}
