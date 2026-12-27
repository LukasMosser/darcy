//! The same cutback failure as the SPE10 Upper Ness sector on three cells.
use darcy::{deck::read_deck, Options, Report, Stats};

fn run(simulator: impl FnOnce(&darcy::deck::Deck, &Options, &mut Vec<Report>) -> Stats) {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.dx.fill(20.);
    d.dy.fill(20.);
    d.dz.fill(2.);
    d.permx.fill(50.);
    d.permy.fill(50.);
    d.permz.fill(50.);
    for well in &mut d.wells {
        well.depth = d.tops[0] + 0.5 * d.dz[0];
    }
    d.controls.clear();
    d.tstep = vec![1.];
    d.wells[0].rate = f64::INFINITY;
    d.wells[0].bhp = 2500.;
    d.wells[1].rate = 100.;
    let opt = Options {
        blocks: vec![1, 2, 3],
        ..Default::default()
    };
    let mut rows = vec![];
    let stats = simulator(&d, &opt, &mut rows);
    assert_eq!((stats.accepted, stats.rejected, rows.len()), (1, 0, 1));
    assert!(stats.max_balance <= opt.balance && stats.max_cnv <= opt.cnv);
    assert!(stats.inventory_error.iter().all(|x| x.abs() < 1e-6));
    let r = &rows[0];
    assert_eq!(r.day, 1.);
    assert!((r.injected[2] - 100.).abs() < 1e-7);
    assert!(r.blocks.iter().all(|b| b.3 > 0. && b.2 + b.3 < 1.));
    // Backward Euler over a single day. No provisional state contributes
    // production during the two accumulation predictor iterations.
    assert_eq!(r.produced, r.production);
    assert!((r.production[0] - 13.91691).abs() < 1e-3);
    assert!((r.production[2] - 94.67182).abs() < 1e-3);
}

#[test]
fn startup_does_not_subdivide_or_double_count_the_first_day() {
    run(|d, opt, rows| darcy::simulate(d, opt, |r| rows.push(r)).unwrap());
}

#[test]
#[cfg(feature = "cuda")]
fn device_gas_front_uses_the_same_full_day_balance() {
    run(|d, opt, rows| darcy::blackoil::simulate(d, opt, |r| rows.push(r)).unwrap());
}

#[test]
#[ignore = "generate the two local SPE10 sectors with python3 bench/scale/generate.py"]
fn field_sector_instantaneous_rates_against_flow() {
    for (name, active) in [("TARBERT", 64369), ("NESS", 64713)] {
        let deck = read_deck(&format!(".data/scale/{name}.DATA")).unwrap();
        let opt = Options {
            max_dt: 1.,
            ..Default::default()
        };
        let mut rows = Vec::new();
        let stats = darcy::simulate(&deck, &opt, |r| rows.push(r)).unwrap();
        assert_eq!((stats.active, stats.rejected), (active, 0));
        assert!(stats.inventory_error.iter().all(|x| x.abs() < 1e-6));
        let input = std::fs::read_to_string(format!("results/scale/flow/{name}.csv")).unwrap();
        let mut lines = input.lines();
        assert!(lines.next().unwrap().starts_with("day,FOPR,FGPR,"));
        assert_eq!(rows.len(), 8);
        let mut sq = [0.; 2];
        let mut peak = [0_f64; 2];
        for row in rows {
            let mut values = lines
                .next()
                .unwrap()
                .split(',')
                .map(|s| s.parse::<f64>().unwrap());
            assert_eq!(values.next().unwrap(), row.day);
            for (j, k) in [0, 2].into_iter().enumerate() {
                let target = values.next().unwrap();
                peak[j] = peak[j].max(target.abs());
                sq[j] += (row.production[k] - target).powi(2);
            }
        }
        assert!(lines.next().is_none());
        for j in 0..2 {
            let nrmse = (sq[j] / 8_f64).sqrt() / peak[j];
            assert!(
                nrmse <= 0.05,
                "{name} instantaneous rate component {j}: {nrmse}"
            );
        }
    }
}

#[test]
#[ignore = "run python3 bench/fetch.py to install SPE1"]
fn kinetic_dissolution_does_not_use_an_equilibrium_gas_guess() {
    // An unrestricted startup predictor applied to DRSDT 0 changed the
    // timestep sequence and raised the peak well error to over 98 psi.
    let deck = read_deck(".data/spe1/SPE1CASE1.DATA").unwrap();
    assert_eq!(deck.drsdt, 0.);
    let reference = std::fs::read_to_string("results/flow/SPE1CASE1.csv").unwrap();
    let mut lines = reference.lines();
    let keys: Vec<_> = lines.next().unwrap().split(',').collect();
    let stats = darcy::simulate(&deck, &Options::default(), |row| {
        let data: Vec<_> = lines.next().unwrap().split(',').collect();
        assert_eq!(data[0].parse::<f64>().unwrap(), row.day);
        assert_eq!(row.bhp.len(), 2);
        for (name, value) in row.bhp {
            let key = format!("WBHP_{name}");
            let index = keys.iter().position(|k| *k == key).unwrap();
            let target = data[index].parse::<f64>().unwrap();
            assert!((value - target).abs() < 15., "{key} on day {}", row.day);
        }
    })
    .unwrap();
    assert_eq!(stats.rejected, 0);
    assert!(lines.next().is_none());
}
