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
        assert_eq!(a.sea.crossflow_loss, b.sea.crossflow_loss);
        assert_eq!(a.sea.well_injection_rates, b.sea.well_injection_rates);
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
fn pressure_diagnostics_keep_only_accepted_connections_and_do_not_change_bhp() {
    let case = Case::new();
    let mut opts = HistoryOptions {
        intervals: usize::MAX,
        event_steps: true,
        ..Default::default()
    };
    let plain = run(&case.deck, &opts);
    opts.completion_history = true;
    let full = run(&case.deck, &opts);
    assert_eq!(plain.steps.len(), full.steps.len());
    for (a, b) in plain.steps.iter().zip(&full.steps) {
        assert!(a.completions.is_none());
        assert_eq!((a.day, a.pressure), (b.day, b.pressure));
        for (x, y) in a.wells.iter().zip(&b.wells) {
            assert_eq!(x.bhp, y.bhp);
        }
        let items = b.completions.as_ref().unwrap();
        assert_eq!(items.len(), if b.day <= 2. { 4 } else { 5 });
        assert!(items.iter().all(|item| item.pressure > 0.));
    }
    opts.reports_only = true;
    let reports = run(&case.deck, &opts);
    assert_eq!(reports.steps.len(), 4);
    let last = reports.steps.last().unwrap().completions.as_ref().unwrap();
    for (x, y) in last.iter().zip(&full.completions) {
        assert_eq!((&x.well, x.ijk, x.pressure), (&y.well, y.ijk, y.pressure));
        assert_eq!(x.rates, y.rates);
    }
}

#[test]
fn report_boundary_restarts_preserve_short_steps_and_flow_tracers() {
    let case = Case::new();
    let opts = HistoryOptions {
        intervals: 4,
        event_steps: true,
        flow_tracers: true,
        ..Default::default()
    };
    let solution = run(&case.deck, &opts);
    let days: Vec<_> = solution
        .steps
        .iter()
        .map(|s| s.day)
        .filter(|d| *d > 1. && *d <= 2.)
        .collect();
    assert_eq!(days, [1.25, 1.5, 1.75, 2.]);
    for s in &solution.steps {
        assert!(s.sea.balance_error < 1e-9 && s.sea.others["DYE"].balance_error < 1e-9);
    }
    split(&case.deck, &case.saved, opts, 1);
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
    check_device_restart(false);
    check_device_restart(true);
}

#[cfg(feature = "cuda")]
fn check_device_restart(flow_tracers: bool) {
    let case = Case::new();
    let mut options = HistoryOptions {
        intervals: 4,
        backend: Backend::GpuVerify,
        flow_tracers,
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

#[test]
fn optional_flow_linear_audit_preserves_the_conservative_history() {
    let case = Case::new();
    let mut options = HistoryOptions {
        intervals: 4,
        flow_tracers: true,
        endpoints: vec![1., 2., 3., 5.],
        ..Default::default()
    };
    let base = run(&case.deck, &options);
    options.audit_tolerance = Some(1e-9);
    assert!(simulate(&case.deck, &Options::default(), &options).is_err());
    options.audit_tracer = Some("DYE".into());
    for invalid in [0., -0.1, 1., 2., f64::NAN, f64::INFINITY] {
        options.audit_tolerance = Some(invalid);
        assert!(simulate(&case.deck, &Options::default(), &options).is_err());
    }
    options.audit_tolerance = None;
    assert_eq!(options.audit_reduction_target(), 1e-2);
    options.endpoint_continuation = true;
    let check = run(&case.deck, &options);
    options.audit_tolerance = Some(1e-9);
    let tight = run(&case.deck, &options);
    assert_eq!(check.steps.len(), tight.steps.len());
    for (a, b) in check.steps.iter().zip(&tight.steps) {
        assert_eq!(a.produced, b.produced);
        assert_eq!(a.sea.others["DYE"].inventory, b.sea.others["DYE"].inventory);
        let audit = b.audit.as_ref().unwrap();
        assert!(audit.reduction <= 1e-9 && audit.linear_defect.abs() < 1e-8);
    }
    assert_eq!(base.steps.len(), check.steps.len());
    let mut previous = 0.;
    let mut total = 0.;
    for (a, b) in base.steps.iter().zip(&check.steps) {
        assert!(a.audit.is_none());
        let audit = b.audit.as_ref().unwrap();
        let tracer = &b.sea.others["DYE"];
        assert_eq!(a.day, b.day);
        assert_eq!(a.produced, b.produced);
        assert_eq!(a.sea.others["DYE"].produced, tracer.produced);
        assert_eq!(a.sea.others["DYE"].inventory, tracer.inventory);
        assert_eq!(audit.rates.len(), b.wells.len());
        assert!(audit.reduction <= 0.01 && audit.clipped >= 0.);
        assert_eq!(audit.injected, tracer.injected);
        total += (b.day - previous) * audit.rates.iter().sum::<f64>();
        assert!((total - audit.produced).abs() < 1e-12);
        assert!(audit.inventory > 0. && tracer.balance_error < 1e-9);
        previous = b.day;
    }
    options.audit_tracer = Some("UNDECLARED".into());
    assert!(simulate(&case.deck, &Options::default(), &options).is_err());
    options.audit_tracer = Some("DYE".into());
    options.flow_tracers = false;
    assert!(simulate(&case.deck, &Options::default(), &options).is_err());
    options.flow_tracers = true;
    options.endpoints.clear();
    assert!(simulate(&case.deck, &Options::default(), &options).is_err());
}
