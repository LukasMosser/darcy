//! A standalone compressible case, and a full-grid test with cached OPM inputs.
use darcy::{
    corner::history::{first_interval, simulate, HistoryOptions},
    Options,
};

fn production_deck() -> String {
    include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 'P' 'FIELD' 1 1 1* 'OIL' /
/
COMPDAT
 'P' 1 1 2 2 OPEN 1* 1.5 /
/
WCONHIST
 'P' OPEN RESV 0.1 0.01 1 /
/
DATES
 8 NOV 1997 /
/
UNSUPPORTED
",
        )
}

#[test]
fn two_days_of_resv_production_with_free_gas() {
    let path = std::env::temp_dir().join(format!("history-{}.DATA", std::process::id()));
    let text = production_deck();
    std::fs::write(&path, &text).unwrap();
    let opt = Options {
        max_dt: 0.5,
        ..Default::default()
    };
    let r = first_interval(&path, &opt, false).unwrap();
    assert_eq!(r.stats.accepted, 4);
    let end = r.steps.last().unwrap();
    assert_eq!(end.day, 2.);
    assert!(end.pressure < r.steps[0].pressure);
    assert_eq!(r.completions[0].ijk, [1, 1, 2]);
    assert!(end.produced.iter().all(|&q| q > 0.));
    assert!(r.cells.iter().any(|s| s.sg > 0.));
    assert!(r.cells.iter().any(|s| s.sg == 0. && s.rs > 0.));
    for k in 0..3 {
        assert!((r.initial[k] - end.inventory[k] - end.produced[k]).abs() / r.initial[k] < 1e-6);
    }
    #[cfg(feature = "cuda")]
    {
        let other = first_interval(&path, &opt, true).unwrap();
        assert!(other.stats.gpu_cpr.unwrap().cycles > 0);
        assert!(other.gpu_updates > 0);
        assert_eq!(other.gpu_updates, other.stats.newton);
        assert!((other.steps.last().unwrap().pressure - end.pressure).abs() < 1e-4);
    }
    #[cfg(not(feature = "cuda"))]
    assert!(first_interval(&path, &opt, true).is_err());
    // Reading a longer prefix must validate the previously unseen controls.
    let mut run = HistoryOptions {
        intervals: 2,
        snapshots: true,
        ..HistoryOptions::default()
    };
    assert!(simulate(&path, &opt, &run).is_err());
    std::fs::write(
        &path,
        text.replace(
            "UNSUPPORTED",
            "WCONHIST
 'P' OPEN RESV 0.2 0.02 2 /
/
DATES
 9 NOV 1997 /
/
END",
        ),
    )
    .unwrap();
    for invalid in [
        vec![2., 2., 3.],
        vec![1., 3.],
        vec![2., 3., 4.],
        vec![f64::NAN, 2., 3.],
    ] {
        run.endpoints = invalid;
        assert!(simulate(&path, &opt, &run).is_err());
    }
    run.endpoints = vec![2., 3.];
    run.legacy_steps = true;
    assert!(simulate(&path, &opt, &run).is_err());
    run.legacy_steps = false;
    run.field_tracer = true;
    assert!(simulate(&path, &opt, &run).is_err());
    run.field_tracer = false;
    let extended = simulate(&path, &opt, &run).unwrap();
    assert_eq!(extended.snapshots.len(), 2);
    assert_eq!(extended.steps.len(), 6);
    assert_eq!(extended.steps[3].produced, end.produced);
    assert!(extended.steps[5].rates[0] > 1.9 * end.rates[0]);
    assert!(extended.steps[5].produced[0] > end.produced[0]);
    assert!(extended.stats.inventory_error.iter().all(|&x| x < 1e-6));
    // The whole well closes. No surface flux or internal crossflow is
    // permitted during that report. WELOPEN restores the prior target.
    let events = text.replace(
        "UNSUPPORTED",
        "WCONPROD
 'P' SHUT 15* /
/
DATES
 9 NOV 1997 /
/
WELOPEN
 'P' OPEN 5* /
/
DATES
 10 NOV 1997 /
/
END",
    );
    std::fs::write(&path, events).unwrap();
    run.intervals = 3;
    run.endpoints.clear();
    let closed = simulate(&path, &opt, &run).unwrap();
    let rows: Vec<_> = closed.steps.iter().filter(|s| s.report).collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[1].shut_wells, ["P"]);
    assert!(rows[1].wells.is_empty());
    assert_eq!(rows[1].rates, [0.; 3]);
    assert_eq!(rows[0].produced, rows[1].produced);
    assert!(rows[2].rates[0] > 0.);
    assert!(rows[2].shut_wells.is_empty());
    assert!(rows[2].produced[0] > rows[1].produced[0]);
    assert!(closed.stats.inventory_error.iter().all(|&x| x < 1e-6));
    std::fs::remove_file(path).unwrap();
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_first_report() {
    let result =
        first_interval(".data/norne/NORNE_ATW2013.DATA", &Options::default(), false).unwrap();
    assert_eq!(result.stats.active, 44431);
    assert_eq!(result.threshold_faces, 95);
    assert_eq!(result.stats.rejected, 0);
    assert_eq!(result.completions.len(), 18);
    assert!(result.stats.inventory_error.iter().all(|&e| e < 1e-6));
    let end = result.steps.last().unwrap();
    assert_eq!(end.day, 8.);
    assert!((end.pressure - 271.32214).abs() < 0.01);
    for (q, reference) in end.produced.iter().zip([34967.15625, 36.031433, 3797905.]) {
        assert!((q / reference - 1.).abs() < 0.001);
    }
    for (name, bhp) in [
        ("C-4H", 267.83047),
        ("B-2H", 270.69983),
        ("D-1H", 219.69374),
    ] {
        let w = end.wells.iter().find(|w| w.name == name).unwrap();
        assert!((w.bhp - bhp).abs() < 0.02);
        if name != "D-1H" {
            assert_eq!(w.rates, [0.; 3]);
            assert!(result
                .completions
                .iter()
                .any(|c| c.well == name && c.rates[2] < 0.));
            assert!(result
                .completions
                .iter()
                .any(|c| c.well == name && c.rates[2] > 0.));
        }
    }
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_gas_injection_and_new_producer() {
    let run = HistoryOptions {
        intervals: 7,
        endpoints: vec![1., 4., 8., 16.5, 25., 41., 56., 87., 115., 143.],
        ..Default::default()
    };
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &Options::default(), &run).unwrap();
    let rows: Vec<_> = result.steps.iter().filter(|r| r.report).collect();
    assert_eq!(
        rows.iter().map(|r| r.day).collect::<Vec<_>>(),
        [8., 25., 41., 56., 87., 115., 143.]
    );
    assert_eq!(result.stats.rejected, 0);
    assert_eq!(result.completions.len(), 27);
    assert_eq!(rows[0].injected, [0.; 3]);
    assert!((rows[1].injected[2] - 392180.973 * 17.).abs() < 1e-4);
    assert!(!rows[0].wells.iter().any(|w| w.injector));
    assert!(rows[1].wells.iter().any(|w| w.name == "C-4H" && w.injector));
    assert_eq!(rows[2].wells.len(), 3);
    assert!(rows[3]
        .wells
        .iter()
        .any(|w| w.name == "D-2H" && w.rates[0] > 0.));
    let last = rows.last().unwrap();
    assert!((last.injected[2] - 129083224.).abs() < 4.);
    assert!((last.pressure - 259.59305).abs() < 0.01);
    for (q, reference) in last
        .produced
        .iter()
        .zip([1334959.625, 1365.22827, 143430432.])
    {
        assert!((q / reference - 1.).abs() < 0.001);
    }
    assert!(result.stats.inventory_error.iter().all(|&x| x < 1e-6));
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_shut_reopen_and_step_selection() {
    let path = ".data/norne/NORNE_ATW2013.DATA";
    let options = HistoryOptions {
        intervals: 19,
        ..Default::default()
    };
    let result = simulate(path, &Options::default(), &options).unwrap();
    let mut previous = 0.;
    for step in &result.steps {
        assert!(step.day > previous && step.day - previous <= 10. + 1e-10);
        previous = step.day;
        for (name, start, end) in [("B-4H", 143., 168.), ("D-4H", 201., 220.)] {
            let producer = step.wells.iter().find(|w| w.name == name);
            let shut = step.day > start && step.day <= end;
            assert_eq!(step.shut_wells.iter().any(|w| w == name), shut);
            if step.day > end {
                assert!(producer.unwrap().rates[0] > 0.);
            } else {
                assert!(producer.is_none());
            }
        }
        if step.day > 229. {
            assert_eq!(step.shut_wells, ["C-1H"]);
        }
    }
    assert!(result.stats.accepted < 63);
    assert_eq!(result.stats.rejected, 0);
    assert!(result.stats.inventory_error.iter().all(|&v| v < 1e-6));
    assert_eq!(result.completions.len(), 37);
    assert_eq!(result.steps.iter().filter(|s| s.report).count(), 19);
    let last = result.steps.last().unwrap();
    assert_eq!(last.day, 252.);
    assert!((last.pressure - 249.21127).abs() < 0.02);
    assert!((last.injected[2] - 440180768.).abs() < 5.);
    for (actual, reference) in last.produced.iter().zip([3748051.75, 4668.193, 422363008.]) {
        assert!((actual / reference - 1.).abs() < 0.015);
    }
}

#[test]
fn seawater_injection_obeys_limits_and_shut_in() {
    use darcy::corner::history::Backend;
    let path = std::env::temp_dir().join(format!("sea-{}.DATA", std::process::id()));
    let text = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace(
            "PROPS",
            "PROPS\nSCALECRS\n YES /\nTRACER\n SEA WAT /\n HTO WAT /\n S36 WAT /\n/",
        )
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 'I' 'FIELD' 1 1 1* 'WATER' /
/
COMPDAT
 'I' 1 1 2 3 OPEN 1* 1.5 /
/
WCONINJE
 'I' WATER OPEN RATE 0.1 1* 80 /
/
WTRACER
 'I' SEA 0.25 1* /
 'I' HTO 1000 /
/
DATES
 7 NOV 1997 /
/
WCONINJE
 'I' WATER OPEN RATE 10 1* 51 /
/
WTRACER
 'I' HTO 0 /
 'I' S36 98 /
/
DATES
 8 NOV 1997 /
/
WELOPEN
 'I' SHUT /
/
DATES
 9 NOV 1997 /
/
END",
        );
    std::fs::write(&path, &text).unwrap();
    let run = |backend| {
        simulate(
            &path,
            &Options {
                cnv: 1e-9,
                balance: 1e-11,
                linear_tolerance: 1e-5,
                ..Default::default()
            },
            &HistoryOptions {
                backend,
                intervals: 3,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let cpu = run(Backend::Cpu);
    let rows: Vec<_> = cpu.steps.iter().filter(|s| s.report).collect();
    assert_eq!(rows.len(), 3);
    assert!((rows[0].injection[1] - 0.1).abs() < 1e-8);
    assert!((rows[1].wells[0].bhp - 51.).abs() < 1e-6);
    assert!(rows[1].injection[1] > 0. && rows[1].injection[1] < 10.);
    assert_eq!(rows[2].injection[1], 0.);
    assert_eq!(rows[2].sea.injected, rows[1].sea.injected);
    assert_eq!(rows[0].sea.others.len(), 1);
    let pulse = &rows[0].sea.others["HTO"];
    assert!((pulse.injected - 100.).abs() < 1e-7);
    assert!((pulse.max_concentration - rows[0].sea.max_concentration * 4000.).abs() < 1e-9);
    for step in &rows[1..] {
        let t = &step.sea.others;
        assert_eq!(t["HTO"].injected, pulse.injected);
        assert_eq!(t["HTO"].injection_rate, 0.);
        assert!((t["HTO"].inventory - pulse.injected).abs() < 1e-9);
        assert!((t["S36"].injected - 98. * (step.injected[1] - rows[0].injected[1])).abs() < 1e-8);
        assert!(t.values().all(|s| s.balance_error < 1e-10));
    }
    let mut day = 0.;
    for s in &cpu.steps {
        assert!(s.day - day <= 0.25 + 1e-12);
        day = s.day;
        assert!((s.sea.injected - 0.25 * s.injected[1]).abs() < 1e-9);
        assert!(s.sea.balance_error < 1e-10);
        assert!(s.sea.max_concentration > 0. && s.sea.max_concentration <= 0.25);
    }
    #[cfg(feature = "cuda")]
    {
        let gpu = run(Backend::GpuVerify);
        assert!(gpu.gpu_well_solves > 0);
        assert_eq!(gpu.gpu_tracer_steps, gpu.stats.accepted);
        assert_eq!(gpu.steps.len(), cpu.steps.len());
        for (a, b) in gpu.steps.iter().zip(&cpu.steps) {
            assert_eq!(a.day, b.day);
            for (name, t) in &b.sea.others {
                let g = &a.sea.others[name];
                assert!(
                    (g.inventory - t.inventory).abs() < 1e-6,
                    "{name} CPU {t:?} GPU {g:?}"
                );
                assert!((g.max_concentration - t.max_concentration).abs() < 1e-6);
            }
        }
        assert!(gpu.max_tracer_difference < 1e-9);
        assert_eq!(gpu.gpu_damping_updates, gpu.stats.newton);
        for (a, b) in cpu.cells.iter().zip(&gpu.cells) {
            assert!((a.sea - b.sea).abs() < 1e-5);
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn field_stop_and_gas_recompletion() {
    let path = std::env::temp_dir().join(format!("field-stop-{}.DATA", std::process::id()));
    let deck = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 P FIELD 1 1 1* OIL /
 I FIELD 2 1 1* GAS /
 C FIELD 1 1 1* GAS /
/
COMPDAT
 P 1 1 1 2 OPEN 1* 1.5 /
 I 2 1 1 2 OPEN 1* 1.5 /
 C 1 1 3 3 OPEN 1* 1.5 /
/
WCONHIST
 P OPEN RESV 0.1 0.01 1 /
/
WCONINJE
 I GAS OPEN RATE 1 1* 80 /
 C GAS OPEN RATE 2 1* 80 /
/
DATES
 7 NOV 1997 /
/
WELOPEN
 C SHUT 0 0 0 2* /
/
WCONHIST
 P OPEN ORAT 3*0 /
/
WCONINJE
 I GAS OPEN RATE 0 1* 80 /
 C GAS OPEN RATE 0 1* 80 /
/
DATES
 8 NOV 1997 /
/
COMPDAT
 C 2 1 3 3 OPEN 1* 1.2 /
/
WCONHIST
 P OPEN RESV 0.2 0.02 2 /
/
WCONINJE
 I GAS OPEN RATE 2 1* 80 /
 C GAS OPEN RATE 1 1* 80 /
/
DATES
 9 NOV 1997 /
/
END",
        );
    std::fs::write(&path, deck).unwrap();
    let run = HistoryOptions {
        intervals: 3,
        ..Default::default()
    };
    let result = simulate(&path, &Options::default(), &run).unwrap();
    std::fs::remove_file(path).unwrap();
    let reports: Vec<_> = result.steps.iter().filter(|s| s.report).collect();
    let [before, stop, after] = reports[..] else {
        panic!("expected three report dates");
    };
    assert_eq!(stop.shut_wells, ["C"]);
    assert_eq!(stop.wells.len(), 2);
    assert!(stop.wells.iter().all(|w| w.bhp > 0. && w.rates == [0.; 3]));
    assert_eq!(stop.produced, before.produced);
    assert_eq!(stop.injected, before.injected);
    assert!(after.rates[0] > 0.);
    assert!((after.injection[2] - 3.).abs() < 1e-8);
    let cells: Vec<_> = result
        .completions
        .iter()
        .filter(|p| p.well == "C")
        .map(|p| p.ijk)
        .collect();
    assert_eq!(cells, [[2, 1, 3]]);
    assert!(result.stats.inventory_error.iter().all(|&v| v < 1e-6));
}

#[test]
fn workover_and_two_water_injectors() {
    let path = std::env::temp_dir().join(format!("two-injectors-{}.DATA", std::process::id()));
    let deck = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /\nTRACER\n SEA WAT /\n/")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 C FIELD 1 1 1* GAS /
/
COMPDAT
 C 1 1 3 3 OPEN 1* 1 /
 C 2 1 1 1 OPEN 1* 1 /
/
WCONINJE
 C GAS OPEN RATE 1 1* 80 /
/
DATES
 7 NOV 1997 /
/
WELOPEN
 C SHUT 0 0 0 2* /
/
WELSPECS
 I FIELD 2 1 1* OIL /
/
COMPDAT
 C 1 1 1 3 OPEN 1* 1.5 /
 C 2 1 1 1 OPEN 1* 1 /
 I 2 1 3 3 OPEN 1* 2 4* Y /
/
WCONINJE
 C WATER OPEN RATE 0.1 1* 80 /
 I WATER OPEN RATE 0.2 1* 80 /
/
WTRACER
 C SEA 1 /
 I SEA 0.25 /
/
DATES
 8 NOV 1997 /
/
WELOPEN
 C SHUT 3* 1 1 /
/
WCONINJE
 C GAS OPEN RATE 2 1* 80 /
/
DATES
 9 NOV 1997 /
/
END",
        );
    std::fs::write(&path, deck).unwrap();
    let run = HistoryOptions {
        intervals: 3,
        ..Default::default()
    };
    let result = simulate(&path, &Options::default(), &run).unwrap();
    std::fs::remove_file(path).unwrap();
    let reports: Vec<_> = result.steps.iter().filter(|s| s.report).collect();
    let [start, both, last] = reports[..] else {
        panic!("expected three report dates");
    };
    assert_eq!(start.sea.injected, 0.);
    assert!((both.injection[1] - 0.3).abs() < 1e-8);
    assert!((both.sea.injection_rate - 0.15).abs() < 1e-8);
    assert!((last.injection[1] - 0.2).abs() < 1e-8);
    assert!((last.injection[2] - 2.).abs() < 1e-8);
    assert!((last.sea.injection_rate - 0.05).abs() < 1e-8);
    assert!((last.sea.injected - 0.2).abs() < 1e-8);
    assert!(last.sea.balance_error < 1e-10);
    // Ordinal 1 still identifies original layer 3 after the workover.
    // The lateral connection remains last despite being shallower.
    let cells: Vec<_> = result
        .completions
        .iter()
        .filter(|p| p.well == "C")
        .map(|p| p.ijk)
        .collect();
    assert_eq!(cells, [[1, 1, 1], [1, 1, 2], [2, 1, 1]]);
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_water_injection_gas_conversion_and_field_restart() {
    let run = HistoryOptions {
        intervals: 29,
        endpoints: std::fs::read_to_string("results/norne/reopen/steps.txt")
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect(),
        ..HistoryOptions::default()
    };
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &Options::default(), &run).unwrap();
    assert_eq!(result.stats.rejected, 0);
    assert_eq!(result.stats.accepted, run.endpoints.len());
    assert!(result.stats.inventory_error.iter().all(|&v| v < 1e-6));
    for (step, &day) in result.steps.iter().zip(&run.endpoints) {
        assert_eq!(step.day, day);
        assert!(step.sea.balance_error < 1e-10);
        if day <= 252. {
            assert_eq!(step.sea.injected, 0.);
            continue;
        }
        let c = step.wells.iter().find(|w| w.name == "C-1H").unwrap();
        assert!(c.injector);
        assert_eq!(c.water_injector, day <= 326.);
        if day <= 326. {
            assert!(step.sea.injection_rate > 0.);
            assert!((step.sea.injection_rate - step.injection[1]).abs() < 1e-7);
            assert_eq!(c.sea_concentration, 1.);
        } else {
            assert_eq!(step.sea.injection_rate, 0.);
            assert!((step.sea.injected - 465520.59).abs() < 0.01);
            if day > 341. && day <= 345. {
                // Six producers and C-1H permit crossflow with zero net
                // rates. Only the disconnected C-4H leaves the equations.
                assert_eq!(step.shut_wells, ["C-4H"]);
                assert_eq!(step.wells.len(), 7);
                assert!(step.wells.iter().all(|w| w.bhp > 0. && w.rates == [0.; 3]));
                assert_eq!(step.rates, [0.; 3]);
                assert_eq!(step.injection, [0.; 3]);
                assert_eq!(step.sea.production_rate, 0.);
            } else {
                assert!(step.sea.production_rate > 0.);
                assert!(c.rates[2] < 0.);
            }
            if day > 345. {
                let c4 = step.wells.iter().find(|w| w.name == "C-4H").unwrap();
                assert!(step.shut_wells.is_empty());
                assert!((c.rates[2] + 543718.785).abs() < 1e-5);
                assert!((c4.rates[2] + 1991812.448).abs() < 1e-5);
                assert_eq!(step.wells.iter().filter(|w| w.rates[0] > 0.).count(), 6);
            }
        }
    }
    let report = |day| {
        result
            .steps
            .iter()
            .find(|s| s.report && s.day == day)
            .unwrap()
    };
    let before = report(341.);
    assert!((before.pressure - 244.65692).abs() < 0.01);
    assert!((before.sea.produced - 0.0061233854).abs() < 1e-5);
    let paused = report(345.);
    assert_eq!(paused.injected, before.injected);
    assert_eq!(paused.produced, before.produced);
    assert_eq!(paused.sea.produced, before.sea.produced);
    let last = result.steps.last().unwrap();
    assert_eq!(last.day, 360.);
    assert!(last.sea.produced > paused.sea.produced);
    assert!(
        (last.injected[2] - paused.injected[2] - 15. * (543718.785 + 1991812.448)).abs() < 1e-4
    );
    assert!(last.sea.max_concentration > 0.99);
    assert!(result.cells.iter().all(|s| s.sea >= 0. && s.sea < 1.0001));
    assert_eq!(result.completions.len(), 48);
    let c4: Vec<_> = result
        .completions
        .iter()
        .filter(|c| c.well == "C-4H")
        .map(|c| c.ijk)
        .collect();
    assert_eq!(c4, [[11, 35, 19], [12, 35, 20]]);
    let e3: Vec<_> = result
        .completions
        .iter()
        .filter(|c| c.well == "E-3H")
        .map(|c| c.ijk[2])
        .collect();
    assert_eq!(e3, [5, 7, 8, 9, 10, 11, 13]);
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_two_water_injectors_and_second_gas_conversion() {
    let run = HistoryOptions {
        intervals: 40,
        newton_only: true,
        ..Default::default()
    };
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &Options::default(), &run).unwrap();
    let dates: Vec<_> = result
        .steps
        .iter()
        .filter(|s| s.report && s.day > 360.)
        .map(|s| s.day as u32)
        .collect();
    assert_eq!(
        dates,
        [390, 414, 421, 424, 439, 441, 452, 475, 480, 484, 502]
    );
    for step in result.steps.iter().filter(|s| s.day > 360.) {
        let day = step.day;
        assert!(step.shut_wells.is_empty());
        let well = |name: &str| step.wells.iter().find(|w| w.name == name);
        let c1 = well("C-1H").unwrap();
        let c2 = well("C-2H");
        let c4 = well("C-4H").unwrap();
        let d2 = well("D-2H").unwrap();
        assert_eq!(c1.water_injector, 424. < day && day <= 439.);
        assert_eq!(c2.is_some(), day > 441.);
        if let Some(c2) = c2 {
            assert!(c2.water_injector && c2.rates[1] < 0.);
            assert_eq!(c2.sea_concentration, 1.);
        }
        assert_eq!(c4.water_injector, 475. < day && day <= 484.);
        assert_eq!(c4.rates == [0.; 3], 414. < day && day <= 421.);
        assert_eq!(d2.rates == [0.; 3], 475. < day && day <= 480.);
        assert!(c4.bhp > 0. && d2.bhp > 0.);
        assert!((step.sea.injection_rate - step.injection[1]).abs() < 1e-6);
        assert!(step.sea.balance_error < 1e-9);
    }
    let last = result.steps.last().unwrap();
    assert!((last.sea.injected - 1_014_840.283).abs() < 1e-5);
    assert!(result.stats.inventory_error.iter().all(|&v| v < 1e-6));
    assert_eq!(result.completions.len(), 54);
    let c2: Vec<_> = result
        .completions
        .iter()
        .filter(|p| p.well == "C-2H")
        .map(|p| p.ijk)
        .collect();
    assert_eq!(c2, [[24, 14, 19], [24, 14, 20], [24, 13, 20]]);
}

#[test]
fn endpoint_snapshots_include_requested_times_but_skip_extra_substeps() {
    let path = std::env::temp_dir().join(format!("darcy-endpoints-{}.DATA", std::process::id()));
    std::fs::write(&path, production_deck()).unwrap();
    let opt = Options {
        max_dt: 0.5,
        ..Default::default()
    };
    let mut run = HistoryOptions {
        intervals: 1,
        endpoints: vec![1., 2.],
        snapshots: true,
        endpoint_snapshots: true,
        ..Default::default()
    };
    let result = simulate(&path, &opt, &run).unwrap();
    assert_eq!(result.steps.len(), 4);
    assert_eq!(
        result.snapshots.iter().map(|s| s.0).collect::<Vec<_>>(),
        [1., 2.]
    );
    run.endpoint_snapshots = false;
    let reports = simulate(&path, &opt, &run).unwrap();
    assert_eq!(reports.snapshots.len(), 1);
    assert_eq!(reports.snapshots[0].0, 2.);
    run.endpoint_snapshots = true;
    run.endpoints.clear();
    assert!(simulate(&path, &opt, &run)
        .err()
        .unwrap()
        .contains("endpoint snapshots"));
    std::fs::remove_file(path).unwrap();
}

#[test]
#[cfg_attr(
    all(feature = "metal", target_os = "macos"),
    ignore = "requires a physical Apple GPU"
)]
fn metal_history_checks_products_balances_and_each_replay_snapshot() {
    use darcy::corner::history::Backend;
    let path = std::env::temp_dir().join(format!("darcy-metal-{}.DATA", std::process::id()));
    std::fs::write(&path, production_deck()).unwrap();
    let opt = Options {
        max_dt: 0.5,
        ..Default::default()
    };
    let run = HistoryOptions {
        intervals: 1,
        backend: Backend::Metal,
        endpoints: vec![0.5, 1., 1.5, 2.],
        snapshots: true,
        endpoint_snapshots: true,
        completion_history: true,
        ..Default::default()
    };
    let result = simulate(&path, &opt, &run);
    #[cfg(not(all(feature = "metal", target_os = "macos")))]
    assert!(result.err().unwrap().contains("requires macOS"));
    #[cfg(all(feature = "metal", target_os = "macos"))]
    {
        let gpu = result.unwrap();
        let cpu = simulate(
            &path,
            &opt,
            &HistoryOptions {
                backend: Backend::Cpu,
                ..run
            },
        )
        .unwrap();
        assert!(gpu.metal_products > 0);
        assert_eq!(gpu.metal_retries, 0);
        assert_eq!(gpu.snapshots.len(), 4);
        assert_eq!(gpu.steps.len(), cpu.steps.len());
        for ((d, states), (t, other)) in gpu.snapshots.iter().zip(&cpu.snapshots) {
            assert_eq!(d, t);
            assert_eq!(states.len(), 6);
            for (a, b) in states.iter().zip(other) {
                assert_eq!(a.global, b.global);
                assert!((a.pressure - b.pressure).abs() < 1e-8);
                assert!((a.sw - b.sw).abs() < 1e-10 && (a.sg - b.sg).abs() < 1e-10);
                assert!((a.rs - b.rs).abs() < 1e-8);
            }
        }
        for (a, b) in gpu.steps.iter().zip(&cpu.steps) {
            assert_eq!(a.day, b.day);
            for k in 0..3 {
                assert!(
                    (a.inventory[k] + a.produced[k] - a.injected[k] - gpu.initial[k]).abs()
                        / gpu.initial[k]
                        < 1e-6
                );
                assert!(
                    (a.completions.as_ref().unwrap()[0].rates[k]
                        - b.completions.as_ref().unwrap()[0].rates[k])
                        .abs()
                        < 1e-8
                );
            }
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[cfg(all(feature = "metal", target_os = "macos"))]
#[test]
#[ignore = "requires a physical Apple GPU"]
fn metal_dry_gas_history_across_a_pinched_layer() {
    use darcy::corner::history::Backend;
    let solve = |backend| {
        simulate(
            "tests/metric_dry.DATA",
            &Options::default(),
            &HistoryOptions {
                intervals: 2,
                backend,
                snapshots: true,
                completion_history: true,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let cpu = solve(Backend::Cpu);
    let gpu = solve(Backend::Metal);
    assert!(gpu.metal_products > 0);
    assert_eq!(gpu.metal_retries, 0);
    assert_eq!(gpu.threshold_faces, 1);
    assert_eq!(gpu.snapshots.len(), 2);
    assert_eq!(cpu.snapshots.len(), 2);
    for ((t, x), (u, y)) in cpu.snapshots.iter().zip(&gpu.snapshots) {
        assert_eq!(t, u);
        assert_eq!((x.len(), y.len()), (3, 3));
        for (a, b) in x.iter().zip(y) {
            assert_eq!(a.global, b.global);
            assert!((a.pressure - b.pressure).abs() < 1e-8);
            assert!((a.sw - b.sw).abs() < 1e-10 && (a.sg - b.sg).abs() < 1e-10);
            assert_eq!((a.rv, b.rv), (0., 0.));
        }
    }
    assert_eq!(cpu.steps.len(), gpu.steps.len());
    for (a, b) in cpu.steps.iter().zip(&gpu.steps) {
        assert_eq!(a.day, b.day);
        let (left, right) = (
            a.completions.as_ref().unwrap(),
            b.completions.as_ref().unwrap(),
        );
        assert_eq!((left.len(), right.len()), (2, 2));
        for (x, y) in left.iter().zip(right) {
            assert_eq!(x.ijk, y.ijk);
            for k in 0..3 {
                assert!((x.rates[k] - y.rates[k]).abs() < 1e-8);
            }
        }
    }
    assert!(gpu.stats.inventory_error.iter().all(|&e| e < 1e-6));
}
