//! METRIC CLI failures and a long regression against the pinned Norne
//! schedule. The latter uses Flow time targets, never a timed run.
use darcy::{
    corner::history::{simulate, HistoryOptions, Step, WellReport},
    Options,
};
use std::process::Command;

#[test]
fn invalid_replay_must_fail_before_reading_the_deck() {
    let path = std::env::temp_dir().join(format!("darcy-grid-{}.txt", std::process::id()));
    for (text, repetitions) in [(" \n\t", 1), ("8\n25\n", 2)] {
        std::fs::write(&path, text).unwrap();
        let mut run = Command::new(env!("CARGO_BIN_EXE_darcy-history"));
        run.arg("missing-for-replay-test.DATA");
        for _ in 0..repetitions {
            run.arg("--endpoints").arg(&path);
        }
        let output = run.output().unwrap();
        std::fs::remove_file(&path).unwrap();
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        let reason = String::from_utf8(output.stderr).unwrap();
        assert!(reason.contains("endpoint"), "{reason}");
    }
}

#[cfg(not(feature = "cuda"))]
#[test]
fn all_gpu_benchmark_flags_reach_backend_selection() {
    // A previous worker failed at argument parsing for the host-well run.
    // On a CPU build every mode must reach the explicit CUDA guard.
    for mode in [
        "--gpu",
        "--gpu-linear",
        "--gpu-assembly",
        "--gpu-host-wells",
        "--gpu-host-tracer",
        "--verify-assembly",
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_darcy-history"))
            .args(["tests/corner.DATA", mode, "--all", "--reports-only"])
            .output()
            .unwrap();
        assert!(!output.status.success() && output.stdout.is_empty());
        let reason = String::from_utf8(output.stderr).unwrap();
        assert!(
            reason.contains("requires --features cuda"),
            "{mode} {reason}"
        );
    }
}

fn connected<'a>(steps: &'a [Step], day: usize, name: &str) -> &'a WellReport {
    let w = steps
        .iter()
        .find(|s| s.report && s.day == day as f64)
        .and_then(|s| s.wells.iter().find(|w| w.name == name))
        .unwrap_or_else(|| panic!("missing {name} at day {day}"));
    assert!(w.bhp > 0. && w.bhp.is_finite(), "{name} at day {day}");
    w
}

fn relative(actual: f64, expected: f64, limit: f64, name: &str) {
    let error = (actual - expected).abs() / expected.abs().max(1.);
    assert!(
        error <= limit,
        "{name} error {error} ({actual} vs {expected})"
    );
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "needs CUDA, bench/norne/fetch.py and --release"]
fn cuda_large_steps_recover_from_bad_pressure_pivots() {
    let run = HistoryOptions {
        intervals: usize::MAX,
        endpoints: std::fs::read_to_string("results/norne/pressure/steps.txt")
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect(),
        backend: darcy::corner::history::Backend::Gpu,
        flow_tracers: true,
        ..Default::default()
    };
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &Options::default(), &run).unwrap();
    assert!(result.gpu_assemblies > 0 && result.stats.rejected > 0);
    assert!(run
        .endpoints
        .iter()
        .all(|t| result.steps.iter().any(|s| s.day == *t)));
    let end = result.steps.last().unwrap();
    assert_eq!(end.day, 3312.);
    relative(end.produced[0], 67_192_112., 0.005, "oil");
    relative(end.sea.others["2FB"].produced, 833_248.125, 0.01, "2FB");
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py and use --release"]
fn all_dates_controls_and_tracer_mass_after_retries() {
    let run = HistoryOptions {
        intervals: usize::MAX,
        endpoints: std::fs::read_to_string("results/norne/pressure/steps.txt")
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect(),
        ..Default::default()
    };
    let options = Options::default();
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &options, &run).unwrap();
    let steps = &result.steps;
    assert_eq!(result.stats.active, 44_431);
    assert_eq!(steps.len(), result.stats.accepted);
    assert_eq!(steps.iter().filter(|s| s.report).count(), 247);
    assert_eq!(result.completions.len(), 155);
    assert!(result.stats.inventory_error.iter().all(|e| e.abs() < 1e-6));
    assert!(run
        .endpoints
        .iter()
        .all(|t| steps.iter().any(|s| s.day == *t)));

    // A failed Newton step must never transport a second dose of a slug.
    // Check the integrals independently, including the first and final step
    // of each tracer and production that continues while injection is off.
    let mut previous = 0.;
    let mut totals = std::collections::BTreeMap::new();
    for step in steps {
        let dt = step.day - previous;
        assert!(dt > 0.);
        previous = step.day;
        let tracers = std::iter::once(("SEA", &step.sea))
            .chain(step.sea.others.iter().map(|(k, v)| (k.as_str(), v)));
        for (name, t) in tracers {
            let (injected, produced) = totals.entry(name).or_insert((0., 0.));
            assert!(t.injection_rate >= 0. && t.production_rate >= 0.);
            *injected += dt * t.injection_rate;
            *produced += dt * t.production_rate;
            relative(t.injected, *injected, 1e-10, name);
            relative(t.produced, *produced, 1e-10, name);
            relative(t.inventory + t.produced, t.injected, 1e-9, name);
            assert_eq!(t.well_concentrations.len(), step.wells.len());
        }
    }

    // The first full-history pilots failed in each of these intervals.
    // D-2H has zero deliverability before recovering. D-1H falls back
    // to the producer pressure floor and later leaves that constraint.
    let well = |day, name| connected(steps, day, name);
    assert!(well(737, "D-2H").rates[0] > 0.);
    assert_eq!(well(755, "D-2H").rates, [0.; 3]);
    assert!(well(786, "D-2H").rates[0] > 0.);
    assert!(well(1001, "D-1H").bhp > 1.01325);
    assert_eq!(well(1018, "D-1H").bhp, 1.01325);
    assert!(well(1018, "D-1H").rates[0] > 0.);
    assert!(well(1024, "D-1H").bhp > 1.01325);
    // A constrained water injector changes phase twice within 18 days.
    // Day 1941 used to abort after a transient Newton correction made
    // the limiting injector rate unbracketable on the coarse replay.
    for day in [1882, 1883, 1901, 1941, 2521] {
        let w = well(day, "C-1H");
        assert!(w.water_injector && w.rates[1] < 0.);
        assert_eq!(w.bhp, 600.);
    }
    let gas = well(1893, "C-1H");
    assert!(gas.injector && !gas.water_injector && gas.bhp < 600.);
    relative(-gas.rates[2], 1_326_147.987, 1e-8, "gas reopening");
    // Daily Flow and GPU Flow agree here. The unrefined CPU reference
    // switches controls repeatedly and stops E-3CH instead.
    assert_eq!(well(2764, "E-3CH").bhp, 1.01325);
    assert!(well(2764, "E-3CH").rates[0] > 0.);
    let group = steps.iter().find(|s| s.day == 2948.).unwrap();
    assert!((41_500.0..=42_000.000_1).contains(&group.injection[1]));

    // Final totals from results/norne/full/flow.json, CPU Flow 2024.10.
    let end = steps.last().unwrap();
    assert_eq!(end.day, 3312.);
    assert!((end.pressure - 272.10275).abs() < 0.5);
    for (v, reference) in end
        .produced
        .iter()
        .zip([67_192_112., 23_245_262., 14_612_706_304.])
    {
        relative(*v, reference, 0.005, "cumulative production");
    }
    assert_eq!(end.sea.others.len(), 6);
    relative(end.sea.produced, 5_354_346.5, 0.005, "SEA");
    for (name, injected, produced, limit) in [
        ("2FB", 4_265_700., 833_248.125, 0.06),
        ("4FB", 6_897_000., 49_128.015_625, 0.01),
        ("DFB", 3_994_300., 965_735.5, 0.005),
        ("HTO", 6_898_000., 169_435.187_5, 0.005),
        ("S36", 1_697_305.75, 123_904.789_062_5, 0.01),
        ("TFB", 8_891_700., 1_438_071.25, 0.03),
    ] {
        relative(end.sea.others[name].injected, injected, 1e-6, name);
        relative(end.sea.others[name].produced, produced, limit, name);
    }
}
