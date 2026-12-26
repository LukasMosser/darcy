//! Restart exactly between accepted METRIC schedule dates.
use darcy::{
    corner::history::{simulate, Backend, HistoryOptions, Solution},
    Options,
};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

const CONTROLS: &str = "SCHEDULE
WELSPECS
 P FIELD 1 1 1* OIL /
 I FIELD 2 1 1* WATER /
/
COMPDAT
 P 1 1 1 2 OPEN 1* 1.5 /
 I 2 1 2 3 OPEN 1* 1.5 /
/
WCONHIST
 P OPEN RESV 0.1 0.01 1 /
/
WCONINJE
 I WATER OPEN RATE 0.1 1* 80 /
/
WTRACER
 I SEA 0.25 /
 I DYE 0.125 /
/
DATES
 7 NOV 1997 /
/
WCONINJE
 I WATER OPEN RATE 0 1* 80 /
/
WCONHIST
 P OPEN ORAT 3*0 /
/
DATES
 8 NOV 1997 /
/
COMPDAT
 I 2 1 1 1 OPEN 1* 1.5 /
/
WCONINJE
 I WATER OPEN RATE 0.2 1* 80 /
/
WTRACER
 I DYE 0 /
/
WCONHIST
 P OPEN RESV 0.2 0.02 2 /
/
DATES
 9 NOV 1997 /
 11 NOV 1997 /
/
END";

struct Case {
    deck: PathBuf,
    saved: PathBuf,
}

impl Case {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "darcy-restart-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).unwrap();
        let deck = dir.join("CASE.DATA");
        let input = include_str!("corner.DATA")
            .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
            .replace(
                "PROPS",
                "PROPS\nSCALECRS\n YES /\nTRACER\n SEA WAT /\n DYE WAT /\n/",
            )
            .replace("50 0 /", "50 0.001 /")
            .replace("SCHEDULE\nEND", CONTROLS);
        fs::write(&deck, input).unwrap();
        Self {
            deck,
            saved: dir.join("CASE.dcr"),
        }
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.saved);
        let _ = fs::remove_file(&self.deck);
        let _ = fs::remove_dir(self.deck.parent().unwrap());
    }
}

fn run(deck: &Path, opts: &HistoryOptions) -> Solution {
    simulate(deck, &Options::default(), opts).unwrap()
}

fn split(deck: &Path, saved: &Path, mut opts: HistoryOptions, report: usize) -> Solution {
    let full = run(deck, &opts);
    opts.checkpoint = Some(saved.into());
    opts.checkpoint_at = Some(report);
    opts.checkpoint_every = Some(1);
    let first = run(deck, &opts);
    assert_eq!(first.steps.iter().filter(|r| r.report).count(), report);
    opts.checkpoint_at = None;
    opts.restart = opts.checkpoint.clone();
    let tail = run(deck, &opts);
    assert_eq!(
        first.stats.accepted + tail.stats.accepted,
        full.stats.accepted
    );
    assert_eq!(first.stats.newton + tail.stats.newton, full.stats.newton);
    assert_eq!(first.stats.linear + tail.stats.linear, full.stats.linear);
    assert_eq!(
        first.stats.rejected + tail.stats.rejected,
        full.stats.rejected
    );
    assert_eq!(tail.initial, full.initial);
    assert!(tail.steps[0].day > first.steps.last().unwrap().day);
    assert_eq!(
        tail.snapshots.len() + first.snapshots.len(),
        full.snapshots.len()
    );
    for (a, b) in first.steps.iter().chain(&tail.steps).zip(&full.steps) {
        assert_eq!(a.day, b.day);
        assert_eq!(a.pressure, b.pressure);
        assert_eq!(a.rates, b.rates);
        assert_eq!(a.produced, b.produced);
        assert_eq!(a.injected, b.injected);
        assert_eq!(a.inventory, b.inventory);
        assert_eq!(a.sea.produced, b.sea.produced);
        assert_eq!(a.sea.injected, b.sea.injected);
        assert_eq!(a.sea.max_change, b.sea.max_change);
        assert_eq!(a.sea.well_concentrations, b.sea.well_concentrations);
        for (name, other) in &b.sea.others {
            let actual = &a.sea.others[name];
            assert_eq!(actual.inventory, other.inventory);
            assert_eq!(actual.produced, other.produced);
            assert_eq!(actual.injected, other.injected);
            assert_eq!(actual.well_concentrations, other.well_concentrations);
        }
        for (x, y) in a.wells.iter().zip(&b.wells) {
            assert_eq!(x.bhp, y.bhp);
            assert_eq!(x.rates, y.rates);
        }
    }
    for (x, y) in tail.cells.iter().zip(&full.cells) {
        assert_eq!(
            [x.pressure, x.sw, x.sg, x.rs, x.rv, x.sea],
            [y.pressure, y.sw, y.sg, y.rs, y.rv, y.sea]
        );
    }
    tail
}

#[test]
fn accepted_state_with_flowing_wells_stop_and_workover() {
    for (report, endpoints) in [
        (1, vec![]),
        (2, vec![]),
        (3, vec![0.5, 1., 2., 2.5, 3., 4., 5.]),
    ] {
        let case = Case::new();
        let tail = split(
            &case.deck,
            &case.saved,
            HistoryOptions {
                intervals: usize::MAX,
                snapshots: true,
                endpoints,
                ..Default::default()
            },
            report,
        );
        assert!(tail.steps[0].sea.others["DYE"].inventory > 0.);
        assert!(tail.steps.last().unwrap().sea.injected > 0.1);
        assert!(tail.cells.iter().any(|s| s.sg > 0.));
    }
}

#[test]
fn refuses_corruption_truncation_overwrite_or_incompatible_inputs() {
    let case = Case::new();
    let mut opts = HistoryOptions {
        intervals: 1,
        checkpoint: Some(case.saved.clone()),
        ..Default::default()
    };
    let bad = |opts: &HistoryOptions| simulate(&case.deck, &Options::default(), opts).is_err();
    opts.checkpoint_every = Some(0);
    assert!(bad(&opts));
    opts.checkpoint_every = None;
    run(&case.deck, &opts);
    let bytes = fs::read(&case.saved).unwrap();
    assert!(bad(&opts));
    assert_eq!(bytes, fs::read(&case.saved).unwrap());
    opts.restart = opts.checkpoint.take();
    assert!(bad(&opts));
    opts.intervals = 4;
    run(&case.deck, &opts);
    let input = fs::read_to_string(&case.deck).unwrap();
    for changed in [
        input.replace("6*100 /", "6*99 /"),
        input.replace("I DYE 0.125", "I DYE 0.122"),
    ] {
        fs::write(&case.deck, changed).unwrap();
        assert!(bad(&opts));
    }
    fs::write(&case.deck, input.replace("RATE 0.2", "RATE 0.15")).unwrap();
    run(&case.deck, &opts);
    for ix in [0, 16, 24, 64, 88, bytes.len() - 1] {
        let mut changed = bytes.clone();
        changed[ix] ^= 1;
        fs::write(&case.saved, changed).unwrap();
        assert!(bad(&opts));
    }
    fs::write(&case.saved, &bytes[..bytes.len() - 1]).unwrap();
    assert!(bad(&opts));
    fs::write(&case.saved, [bytes, vec![0]].concat()).unwrap();
    assert!(bad(&opts));
}

#[test]
fn command_line_report_filter_and_resume() {
    let case = Case::new();
    let invoke = |args: &[&str]| {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_darcy-history"))
            .arg(&case.deck)
            .args(["--all", "--reports-only"])
            .args(args)
            .arg(&case.saved)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let before = invoke(&["--checkpoint-at", "2", "--checkpoint"]);
    let after = invoke(&["--restart"]);
    for text in [&before, &after] {
        assert_eq!(text.matches("\"TIME\":").count(), 2);
        assert_eq!(text.matches("\"report\":true").count(), 2);
        assert!(!text.contains("\"report\":false"));
    }
    assert!(!before.contains("\"TIME\":5,"));
    assert!(after.contains("\"TIME\":5,"));
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py and use release mode"]
fn norne_restart_after_first_report() {
    let case = Case::new();
    split(
        Path::new(".data/norne/NORNE_ATW2013.DATA"),
        &case.saved,
        HistoryOptions {
            intervals: 2,
            backend: Backend::Cpu,
            ..Default::default()
        },
        1,
    );
}

#[cfg(feature = "cuda")]
#[test]
fn restore_device_mass_after_tracer_injection() {
    let case = Case::new();
    let mut options = HistoryOptions {
        intervals: 4,
        backend: Backend::GpuVerify,
        ..Default::default()
    };
    let full = run(&case.deck, &options);
    options.checkpoint = Some(case.saved.clone());
    options.checkpoint_at = Some(1);
    run(&case.deck, &options);
    options.restart = options.checkpoint.take();
    options.checkpoint_at = None;
    let tail = run(&case.deck, &options);
    assert!(tail.gpu_tracer_steps > 0);
    assert!(tail.max_tracer_difference < 1e-9);
    for (x, y) in tail.cells.iter().zip(&full.cells) {
        assert!((x.sea - y.sea).abs() < 1e-8);
    }
}
