//! Six-cell METRIC control changes, including producer BHP fallback.
use darcy::{
    corner::history::{simulate, HistoryOptions},
    Options,
};

#[test]
fn metric_group_controls() {
    let text = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 P WEST 1 1 1* OIL /
 Q EAST 2 1 1* OIL /
 I INJE 1 1 1* WATER /
 J INJE 2 1 1* WATER /
/
GRUPTREE
 WEST PROD /
 EAST PROD /
 PROD FIELD /
 INJE FIELD /
/
COMPDAT
 P 1 1 2 2 OPEN 1* 1.5 /
 Q 2 1 2 2 OPEN 1* 1.5 /
 I 1 1 3 3 OPEN 1* 1.5 /
 J 2 1 3 3 OPEN 1* 0.75 /
/
WCONINJE
 I WATER OPEN RATE 0.08 1* 90 /
 J WATER OPEN RATE 0.08 1* 90 /
/
GCONINJE
 FIELD WATER RATE 0.05 /
/
WCONPROD
 P OPEN GRUP 5* 5 /
 Q OPEN GRUP 5* 5 /
/
GCONPROD
 PROD ORAT 0.06 /
/
DATES
 7 NOV 1997 /
/
GCONPROD
 PROD WRAT 1* 0.01 /
/
DATES
 8 NOV 1997 /
/
GCONPROD
 PROD GRAT 2* 0.6 /
/
DATES
 9 NOV 1997 /
/
GCONPROD
 PROD LRAT 3* 0.07 /
/
DATES
 10 NOV 1997 /
/
GCONPROD
 PROD RESV 11* 0.07 /
/
DATES
 11 NOV 1997 /
/
GCONPROD
 PROD ORAT 40 /
/
WCONPROD
 P OPEN ORAT 20 4* 40 /
 Q SHUT /
/
DATES
 12 NOV 1997 /
/
END",
        );
    let path = std::env::temp_dir().join(format!("darcy-groups-{}.DATA", std::process::id()));
    std::fs::write(&path, text).unwrap();
    let options = Options {
        max_dt: 0.5,
        ..Options::default()
    };
    let run = HistoryOptions {
        intervals: 6,
        ..HistoryOptions::default()
    };
    let cpu = simulate(&path, &options, &run).unwrap();
    let dates = cpu.steps.iter().filter(|s| s.report).collect::<Vec<_>>();
    assert_eq!(dates.len(), 6);
    for date in &dates {
        assert!((date.injection[1] - 0.05).abs() < 1e-8);
    }
    assert!((dates[0].rates[0] - 0.06).abs() < 1e-8);
    // On the first substep equal phase mobilities cancel in both ratios.
    // Producers have identical WI. Injector I has twice J's WI.
    let initial = darcy::corner::Reservoir::read(&path)
        .unwrap()
        .initialize()
        .unwrap();
    let a = initial[2].pressure - 5.;
    let b = initial[3].pressure - 5.;
    let first = &cpu.steps[0].wells;
    assert!((first[0].rates[0] - 0.06 * a / (a + b)).abs() < 1e-8);
    let a = 2. * (90. - initial[4].pressure);
    let b = 90. - initial[5].pressure;
    assert!((first[2].rates[1] + 0.05 * a / (a + b)).abs() < 1e-8);
    assert!((dates[1].rates[1] - 0.01).abs() < 1e-8);
    assert!((dates[2].rates[2] - 0.6).abs() < 1e-8);
    assert!((dates[3].rates[0] + dates[3].rates[1] - 0.07).abs() < 1e-8);
    assert!(dates[4].rates[0] > 0.);
    assert_eq!(dates[5].wells[0].bhp, 40.);
    assert!(dates[5].rates[0] > 0. && dates[5].rates[0] < 20.);
    assert!(cpu.stats.inventory_error.iter().all(|e| e.abs() < 1e-6));
    #[cfg(feature = "cuda")]
    {
        use darcy::corner::history::Backend;
        let verify = HistoryOptions {
            backend: Backend::GpuVerify,
            ..run
        };
        let gpu = simulate(&path, &options, &verify).unwrap();
        assert!(gpu.gpu_well_solves > 0);
        assert!(gpu.max_well_difference < 1e-6);
        let other = gpu.steps.iter().filter(|s| s.report).collect::<Vec<_>>();
        assert_eq!(dates.len(), other.len());
        for (a, b) in dates.iter().zip(other) {
            assert_eq!(a.day, b.day);
            for k in 0..3 {
                assert!((a.rates[k] - b.rates[k]).abs() < 1e-4 * (1. + a.rates[k].abs()));
            }
        }
    }
    std::fs::remove_file(path).unwrap();
}

#[test]
fn pressure_constraints_block_reverse_delivery_and_release_on_reopening() {
    let text = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 P FIELD 1 1 1* OIL /
 I FIELD 2 1 1* WATER /
/
COMPDAT
 P 1 1 2 2 OPEN 1* 1.5 /
 I 2 1 2 3 OPEN 1* 1.5 /
/
WCONPROD
 P OPEN ORAT 0.025 4* 85 /
/
WCONINJE
 I GAS OPEN RATE 1.0 1* 15 /
/
DATES
 7 NOV 1997 /
/
WCONPROD
 P OPEN ORAT 0.025 4* 5 /
/
WCONINJE
 I GAS OPEN RATE 1.0 1* 85 /
/
DATES
 8 NOV 1997 /
/
END",
        );
    let path = std::env::temp_dir().join(format!("darcy-reverse-{}.DATA", std::process::id()));
    std::fs::write(&path, text).unwrap();
    let check = |backend| {
        let run = HistoryOptions {
            backend,
            intervals: 2,
            reports_only: true,
            ..Default::default()
        };
        let result = simulate(&path, &Options::default(), &run).unwrap();
        let [closed, flowing] = result.steps.as_slice() else {
            panic!("expected two report dates")
        };
        assert_eq!(closed.injection, [0.; 3]);
        assert_eq!(closed.rates, [0.; 3]);
        assert_eq!(closed.wells[0].bhp, 85.);
        assert_eq!(closed.wells[1].bhp, 15.);
        assert!((flowing.injection[2] - 1.).abs() < 1e-8);
        assert!((flowing.rates[0] - 0.025).abs() < 1e-8);
        assert!(result.stats.inventory_error.iter().all(|e| e.abs() < 1e-6));
    };
    check(darcy::corner::history::Backend::Cpu);
    #[cfg(feature = "cuda")]
    check(darcy::corner::history::Backend::GpuVerify);
    std::fs::remove_file(path).unwrap();
}
