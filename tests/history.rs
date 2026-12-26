//! A standalone compressible case, and a full-grid test with cached OPM inputs.
use darcy::{corner::history::first_interval, Options};

#[test]
fn two_days_of_resv_production_with_free_gas() {
    let path = std::env::temp_dir().join(format!("history-{}.DATA", std::process::id()));
    let text = include_str!("corner.DATA")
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
        );
    std::fs::write(&path, text).unwrap();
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
        assert!((other.steps.last().unwrap().pressure - end.pressure).abs() < 1e-4);
    }
    #[cfg(not(feature = "cuda"))]
    assert!(first_interval(&path, &opt, true).is_err());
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
