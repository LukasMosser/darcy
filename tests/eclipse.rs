//! Normal CI exercises Eclipse binary interchange without a Flow installation.
use darcy::{
    corner::history::{simulate, HistoryOptions, Solution},
    Options,
};
use std::{
    fs,
    path::{Path, PathBuf},
};

#[path = "eclipse/fixture.rs"]
mod fixture;
use fixture::{offset, restart, run, Case};

#[test]
fn reads_the_selected_seqnum_restores_tracers_and_reopens() {
    let case = Case::new();
    let baseline = run(&case.deck(), HistoryOptions::default()).unwrap();
    let f = case.export("ONE.UNRST", 1);
    let s = case.export("TWO.UNRST", 2);
    let mut bytes = fs::read(&f).unwrap();
    let second = fs::read(&s).unwrap();
    let h = offset(&second, b"INTEHEAD");
    assert_eq!(
        second[h + 64 * 4..h + 67 * 4],
        [29_i32, 2, 2000].map(i32::to_be_bytes).concat()
    );
    assert_eq!(&bytes[..8], b"\0\0\0\x10SEQN");
    bytes.extend_from_slice(&second);
    let both = case.0.join("BOTH.UNRST");
    fs::write(&both, bytes).unwrap();
    for report in [1, 2] {
        let rest = run(&case.deck(), restart(&both, report)).unwrap();
        assert_eq!(rest.steps.len(), 4 - report);
        for (a, b) in rest.steps.iter().zip(&baseline.steps[report..]) {
            assert_eq!(a.day, b.day);
            assert!(
                (a.pressure - b.pressure).abs() < 1e-4,
                "day {} {} vs {}",
                a.day,
                a.pressure,
                b.pressure
            );
            assert!((a.produced[0] - b.produced[0]).abs() < 1e-5);
            assert!((a.sea.injected - b.sea.injected).abs() < 1e-8);
            assert!((a.sea.others["DYE"].injected - b.sea.others["DYE"].injected).abs() < 1e-8);
            assert!(a.sea.balance_error < 1e-12 && a.sea.others["DYE"].balance_error < 1e-12);
        }
    }
    let text = fs::read_to_string(case.deck()).unwrap();
    fs::write(
        case.deck(),
        text.replace("SOLUTION", "SOLUTION\nRESTART\n 'BOTH' 2 /"),
    )
    .unwrap();
    assert_eq!(
        run(&case.deck(), HistoryOptions::default()).unwrap().steps[0].day,
        3.
    );
    assert!(run(&case.deck(), restart(&both, 1)).is_err());
}

#[test]
fn restart_can_replace_equil_and_rsvd_but_needs_capillary_endpoints() {
    let case = Case::new();
    let path = case.export("INITIAL.UNRST", 2);
    let expected = run(&case.deck(), restart(&path, 2)).unwrap();
    assert!(!expected.reconstructed_initial);
    let deck = fs::read_to_string(case.deck()).unwrap();
    let start = deck.find("EQUIL\n").unwrap();
    let end = deck.find("SUMMARY\n").unwrap();
    let mut replacement = deck;
    replacement.replace_range(start..end, "RESTART\n 'INITIAL' 2 /\n");
    fs::write(case.deck(), replacement).unwrap();
    let actual = run(&case.deck(), HistoryOptions::default()).unwrap();
    assert!(actual.reconstructed_initial);
    assert_eq!(expected.steps.len(), actual.steps.len());
    for (a, b) in actual.steps.iter().zip(&expected.steps) {
        assert_eq!(a.day, b.day);
        assert!((a.pressure - b.pressure).abs() < 1e-9);
        assert!((a.sea.produced - b.sea.produced).abs() < 1e-10);
        assert_eq!(a.produced, b.produced);
    }
    assert!(actual.stats.inventory_error.iter().all(|e| *e < 1e-7));
    let mut bytes = fs::read(&path).unwrap();
    let i = offset(&bytes, b"PPCW    ") - 24;
    bytes[i..i + 4].copy_from_slice(b"NONE");
    fs::write(path, bytes).unwrap();
    let err = run(&case.deck(), HistoryOptions::default()).err().unwrap();
    assert!(err.contains("PPCW"), "{err}");
}

#[test]
fn standard_vectors_continue_without_darcy_metadata_and_handoff_to_native() {
    let case = Case::new();
    let file = case.export("SOURCE.UNRST", 2);
    let mut bytes = fs::read(&file).unwrap();
    // Drop all three Darcy-specific records. This input now has only
    // ordinary Eclipse fields and no timestep proposal or phase flags.
    let start = offset(&bytes, b"DRCYACT ") - 28;
    let end = offset(&bytes, b"STARTSOL") - 28;
    bytes.drain(start..end);
    let path = case.0.join("STANDARD.UNRST");
    fs::write(&path, bytes).unwrap();
    let baseline = run(&case.deck(), restart(&path, 2)).unwrap();
    let dcr = case.0.join("THREE.dcr");
    let third = run(
        &case.deck(),
        HistoryOptions {
            checkpoint_at: Some(3),
            checkpoint: Some(dcr.clone()),
            ..restart(&path, 2)
        },
    )
    .unwrap();
    assert_eq!(third.steps[0].day, 3.);
    let result = run(
        &case.deck(),
        HistoryOptions {
            restart: Some(dcr),
            ..Default::default()
        },
    )
    .unwrap();
    let after = result.steps.last().unwrap();
    assert_eq!(after.day, 4.);
    assert_eq!(after.pressure, baseline.steps[1].pressure);
    assert_eq!(after.sea.injected, baseline.steps[1].sea.injected);
    assert!(after.sea.injected > third.steps[0].sea.injected);
    assert!(after.sea.balance_error < 1e-12);
    assert_eq!(after.sea.others["DYE"].injected, after.sea.injected * 0.5);
}

#[test]
fn rejects_nonfinite_wrong_date_grid_units_and_missing_or_corrupt_records() {
    let case = Case::new();
    let file = case.export("ORIGINAL.UNRST", 1);
    let data = fs::read(&file).unwrap();
    let bad = case.0.join("CORRUPT.UNRST");
    let rejects = |bytes: &[u8]| {
        fs::write(&bad, bytes).unwrap();
        assert!(run(&case.deck(), restart(&bad, 1)).is_err());
    };
    let h = offset(&data, b"INTEHEAD");
    for (offset, value) in [
        (0, 0),
        (32, 0),
        (h + 2 * 4, 2),
        (h + 8 * 4, 3),
        (h + 11 * 4, 5),
        (h + 64 * 4, 26),
        (h + 24 * 4, -1),
        (h + 34 * 4, 1),
        (
            offset(&data, b"PRESSURE"),
            (f64::NAN.to_bits() >> 32) as i32,
        ),
        (offset(&data, b"SWAT    "), (1.5_f64.to_bits() >> 32) as i32),
        (offset(&data, b"DRCYACT "), 5),
        (offset(&data, b"ICON    ") + 4, 3),
        (offset(&data, b"XWEL    ") - 16, i32::MAX),
    ] {
        let mut changed = data.clone();
        changed[offset..offset + 4].copy_from_slice(&value.to_be_bytes());
        rejects(&changed);
    }
    for n in [1, 25, data.len() - 1, data.len() - 24] {
        rejects(&data[..n]);
    }
    rejects(&[data.as_slice(), data.as_slice()].concat());
    for step in [0, 2, 4] {
        assert!(run(&case.deck(), restart(&file, step)).is_err());
    }
    assert!(run(
        &case.deck(),
        HistoryOptions {
            unrst: Some(file.clone()),
            ..Default::default()
        }
    )
    .is_err());
    assert_eq!(data, fs::read(file).unwrap());
}

#[test]
#[ignore = "requires the day 8 and day 502 Flow archives under .data"]
fn resumes_flow_norne_with_and_without_an_injected_plume() {
    for (folder, n, day) in [("8", 1, 25.), ("502", 40, 505.)] {
        let path = PathBuf::from(format!(".data/norne-{folder}-flow/NORNE_ATW2013.UNRST"));
        let result = simulate(
            ".data/norne/NORNE_ATW2013.DATA",
            &Options {
                max_dt: 1.,
                ..Default::default()
            },
            &HistoryOptions {
                intervals: n + 1,
                completion_history: true,
                flow_tracers: true,
                newton_only: true,
                ..restart(&path, n)
            },
        )
        .unwrap();
        let last = result.steps.last().unwrap();
        assert_eq!(last.day, day);
        if n == 1 {
            assert!((last.pressure - 270.30661).abs() < 0.01);
            assert!((last.produced[0] - 131518.).abs() < 1.);
            assert_eq!(last.sea.injected, 0.);
        } else {
            // Daily Flow→Flow control from results/norne/restart/handoffs.json.
            // Keep the original default tolerances comparison alongside
            // the tighter Flow run in results/norne/restart/switch.json.
            assert_eq!(result.steps.len(), 3);
            for (s, (pressure, limit)) in result.steps.iter().zip([
                (312.122314, 1.08),
                (365.719604, 5.37),
                (382.881226, 1.37),
            ]) {
                let well = s.wells.iter().find(|w| w.name == "C-1H").unwrap();
                assert!(well.water_injector && (well.bhp - pressure).abs() < limit);
            }
            for (s, (reference, limit, rates)) in result.steps.iter().zip([
                (310.972238, 0.079, [2967.730, 1030.920, 969.976, 1345.466]),
                (360.362778, 0.010, [2700.682, 1189.510, 930.084, 1493.824]),
                (381.517464, 0.003, [2778.728, 1318.917, 884.677, 1331.779]),
            ]) {
                let well = s.wells.iter().find(|w| w.name == "C-1H").unwrap();
                assert!((well.bhp - reference).abs() < limit);
                let perfs = s.completions.as_ref().unwrap();
                for (k, expected) in [16, 18, 19, 20].into_iter().zip(rates) {
                    let p = perfs
                        .iter()
                        .find(|p| p.well == "C-1H" && p.ijk == [26, 44, k])
                        .unwrap();
                    assert!((p.rates[1] + expected).abs() < 2.2);
                }
            }
            assert!((last.produced[0] - 10_064_715.).abs() < 0.03);
            assert!((last.pressure - 239.389084).abs() < 0.001);
            let since_restart = last.sea.produced - 8.426321074346555;
            assert!((since_restart - 0.3430628180503845).abs() < 1e-6);
            assert!((last.sea.injected - 1_054_417.230826).abs() < 1e-5);
            assert!((last.sea.opening_balance + 1797.162535).abs() < 1e-5);
            assert!(last.sea.balance_error < 1e-10);
        }
    }
}

#[test]
fn omitted_thresholds_survive_eclipse_exchange() {
    let case = Case::new();
    let text = fs::read_to_string(case.deck())
        .unwrap()
        .replace("EQLDIMS\n 1 100", "EQLDIMS\n 2 100")
        .replace(
            "SOLUTION\nEQUIL",
            "EQLNUM\n 1 2 1 2 1 2 /\nSOLUTION\nTHPRES\n 1 2 /\n/\nEQUIL",
        )
        .replace(
            "RSVD\n 90 10 130 10 /",
            " 100 52 110 0 100 0 1 0 0 /\nRSVD\n 90 10 130 10 /\n 90 10 130 10 /",
        );
    fs::write(case.deck(), text).unwrap();
    let baseline = run(&case.deck(), HistoryOptions::default()).unwrap();
    assert!(baseline.threshold_faces > 0);
    let path = case.export("THRESH.UNRST", 1);
    let bytes = fs::read(&path).unwrap();
    let base = offset(&bytes, b"THRESHPR");
    let p = f64::from_be_bytes(bytes[base + 8..base + 16].try_into().unwrap());
    assert!(p > 0.);
    assert_eq!(bytes[base + 8..base + 16], bytes[base + 16..base + 24]);
    let other = run(&case.deck(), restart(&path, 1)).unwrap();
    assert_eq!(other.threshold_faces, baseline.threshold_faces);
    assert!(
        (other.steps.last().unwrap().pressure - baseline.steps.last().unwrap().pressure).abs()
            < 1e-4
    );
}

#[test]
fn metric_dry_gas_conserves_components_and_resumes_from_native_checkpoint() {
    let case = Case::new();
    let deck = Path::new("tests/metric_dry.DATA");
    let model = darcy::corner::Reservoir::read(deck).unwrap();
    let initial = model.initialize().unwrap();
    assert_eq!(model.grid.removed, 1);
    assert_eq!(model.connections.len(), 2);
    assert!(model.connections.iter().any(|e| (e.a, e.b) == (0, 2)));
    assert!(model
        .connections
        .iter()
        .any(|e| (e.a, e.b, e.trans) == (2, 3, 5.)));
    assert_eq!(initial.len(), 3);
    for (s, sw) in initial.iter().zip([0.1, 0.55, 1.]) {
        assert!((s.sw - sw).abs() < 1e-12);
        assert_eq!(s.rv, 0.);
        assert_eq!(s.vaporized_oil, 0.);
    }
    let baseline = run(deck, HistoryOptions::default()).unwrap();
    assert_eq!(baseline.threshold_faces, 1);
    assert_eq!(baseline.steps.len(), 2);
    for step in &baseline.steps {
        assert!((step.injected[1] - 0.1 * step.day).abs() < 1e-8);
        for k in 0..3 {
            let drift =
                step.inventory[k] + step.produced[k] - step.injected[k] - baseline.initial[k];
            assert!(drift.abs() / baseline.initial[k] < 1e-6);
        }
    }
    let checkpoint = case.0.join("DRY.dcr");
    run(
        deck,
        HistoryOptions {
            checkpoint: Some(checkpoint.clone()),
            checkpoint_at: Some(1),
            ..Default::default()
        },
    )
    .unwrap();
    let resumed = run(
        deck,
        HistoryOptions {
            restart: Some(checkpoint),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(resumed.steps.len(), 1);
    assert_eq!(resumed.steps[0].pressure, baseline.steps[1].pressure);
    assert_eq!(resumed.steps[0].inventory, baseline.steps[1].inventory);
    let out = case.0.join("DRY.UNRST");
    for options in [
        HistoryOptions {
            unrst: Some(out.clone()),
            ..Default::default()
        },
        restart(&out, 1),
    ] {
        let err = run(deck, options).err().unwrap();
        assert!(err.contains("PVDG"), "{err}");
        assert!(!out.exists());
    }
}

#[test]
fn permuted_connections_continue_through_shut_in_and_reopening() {
    let case = Case::new();
    // Exercise an explicit shut-in in addition to the existing zero-rate case.
    let deck = fs::read_to_string(case.deck()).unwrap();
    fs::write(
        case.deck(),
        deck.replace("I WATER OPEN RATE 0 1* 80", "I WATER SHUT RATE 0 1* 80"),
    )
    .unwrap();
    let original = case.export("ORIGINAL.UNRST", 1);
    let swapped = case.permute_injector(&original);
    let resume = |path: &Path| {
        run(
            &case.deck(),
            HistoryOptions {
                completion_history: true,
                snapshots: true,
                ..restart(path, 1)
            },
        )
        .unwrap()
    };
    let baseline = resume(&original);
    let result = resume(&swapped);
    for solution in [&baseline, &result] {
        assert_eq!(solution.steps.len(), 3);
        assert_eq!(solution.snapshots.len(), 3);
        assert!(solution.steps[0].injection[1] > 0.);
        assert_eq!(solution.steps[1].shut_wells, ["I"]);
        assert_eq!(solution.steps[1].injection[1], 0.);
        assert!(solution.steps[2].injection[1] > 0.);
    }
    for (a, b) in baseline.steps.iter().zip(&result.steps) {
        assert_eq!(a.day, b.day);
        assert_eq!(a.wells.len(), b.wells.len());
        for (x, y) in a.wells.iter().zip(&b.wells) {
            assert_eq!(x.name, y.name);
            assert!((x.bhp - y.bhp).abs() < 1e-4);
        }
        let left = a.completions.as_ref().unwrap();
        let right = b.completions.as_ref().unwrap();
        assert_eq!(left.len(), if a.day == 3. { 2 } else { 4 });
        assert_eq!(left.len(), right.len());
        for (x, y) in left.iter().zip(right) {
            assert_eq!((&x.well, x.ijk), (&y.well, y.ijk));
            assert!((x.pressure - y.pressure).abs() < 1e-4);
            for (q, r) in x.rates.into_iter().zip(y.rates) {
                assert!((q - r).abs() < 1e-5, "day {} {} {:?}", a.day, x.well, x.ijk);
            }
        }
        for (x, y) in [
            (&a.sea, &b.sea),
            (&a.sea.others["DYE"], &b.sea.others["DYE"]),
        ] {
            assert!((x.inventory - y.inventory).abs() < 1e-8);
            assert!((x.injected - y.injected).abs() < 1e-8);
            assert!((x.produced - y.produced).abs() < 1e-8);
            assert!(x.balance_error.abs() < 1e-12 && y.balance_error.abs() < 1e-12);
        }
    }
    for ((day, left), (other, right)) in baseline.snapshots.iter().zip(&result.snapshots) {
        assert_eq!(day, other);
        assert_eq!((left.len(), right.len()), (6, 6));
        for (x, y) in left.iter().zip(right) {
            assert_eq!(x.global, y.global);
            assert!((x.pressure - y.pressure).abs() < 1e-4);
            for (a, b) in [
                (x.sw, y.sw),
                (x.sg, y.sg),
                (x.rs, y.rs),
                (x.rv, y.rv),
                (x.sea, y.sea),
            ] {
                assert!((a - b).abs() < 1e-8, "day {day} cell {}", x.global);
            }
        }
    }
}

#[test]
fn invalid_active_connections_fail_before_the_first_continuation_report() {
    let case = Case::new();
    let original = case.export("ORIGINAL.UNRST", 1);
    let bytes = fs::read(&original).unwrap();
    let (ic, width) = fixture::injector_windows(&bytes, b"ICON    ", 32);
    for (name, diagnostic) in [
        ("duplicate", "ambiguous completion on I"),
        ("inactive", "missing I completion [2, 1, 3]"),
    ] {
        let mut copy = bytes.clone();
        let second = ic + width;
        if name == "duplicate" {
            copy.copy_within(ic + 4..ic + 16, second + 4);
        } else {
            copy[second + 20..second + 24].fill(0);
        }
        let input = case.0.join(format!("{name}.UNRST"));
        let output = case.0.join(format!("{name}-next.UNRST"));
        fs::write(&input, copy).unwrap();
        let result = run(
            &case.deck(),
            HistoryOptions {
                completion_history: true,
                checkpoint_at: Some(2),
                unrst: Some(output.clone()),
                ..restart(&input, 1)
            },
        );
        let Err(error) = result else {
            panic!("accepted {name} connection")
        };
        assert!(error.contains(diagnostic), "{error}");
        assert!(!output.exists(), "wrote a continuation for {name}");
    }
    assert_eq!(fs::read(original).unwrap(), bytes);
}
