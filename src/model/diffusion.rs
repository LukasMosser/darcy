//! Closed FIELD oil strip with linear storage and unit surface mobility.
use super::*;
use std::f64::consts::PI;

const LENGTH: f64 = 1000.;
const WIDTH: f64 = 100.;
const HEIGHT: f64 = 5.;
const K: f64 = 150.;
const POROSITY: f64 = 0.2;
const SLOPE: f64 = 1e-4;

fn mode(i: usize, n: usize) -> f64 {
    (PI * (i as f64 + 0.5) / n as f64).cos()
}

fn strip(n: usize) -> Deck {
    let mut d = crate::deck::read_deck("tests/aquifer.DATA").unwrap();
    d.aquifers.clear();
    d.nx = n;
    d.dx = vec![LENGTH / n as f64; n];
    d.dy = vec![WIDTH; n];
    d.dz = vec![HEIGHT; n];
    d.tops = vec![4997.5; n];
    d.actnum = vec![1.; n];
    d.poro = vec![POROSITY; n];
    d.permx = vec![K; n];
    d.permy = vec![K; n];
    d.permz = vec![K; n];
    d.swat = vec![0.; n];
    d.sgas = vec![0.; n];
    d.pressure = (0..n).map(|i| 2000. + 100. * mode(i, n)).collect();
    d.rock[1] = 0.;
    d.pvdo = vec![vec![1000., 1. / 0.9, 0.9], vec![3000., 1. / 1.1, 1.1]];
    d
}

fn profile_error(m: &Model<'_>, amplitude: f64) -> f64 {
    let n = m.state.len();
    let error = m
        .state
        .iter()
        .enumerate()
        .map(|(i, s)| (s.p - 2000. - amplitude * mode(i, n)).powi(2))
        .sum::<f64>();
    (error / n as f64).sqrt()
}

fn errors(n: usize, steps: usize) -> (f64, f64) {
    let d = strip(n);
    let mut m = Model::new(&d).unwrap();
    m.volume = m.pv.iter().sum();
    let dx = LENGTH / n as f64;
    let pv = dx * HEIGHT * WIDTH * POROSITY / (9702. / 1728.);
    let t = 0.001127116 * K * WIDTH * HEIGHT / dx;
    let c = pv * SLOPE;
    let theta = PI / n as f64;
    let lambda_h = 4. * (t / c) * (theta / 2.).sin().powi(2);
    let lambda = (t / c) * theta.powi(2);
    let dt = 1. / (lambda * steps as f64);
    let opt = Options {
        cnv: 1e-11,
        balance: 1e-12,
        linear_tolerance: 1e-10,
        ..Default::default()
    };
    let check = |m: &Model<'_>, amp: f64| {
        let mean = m.state.iter().map(|s| s.p).sum::<f64>() / n as f64;
        let [oil, water, gas] = m.inventory().0;
        assert!((mean - 2000.).abs() < 1e-7);
        assert!((oil / (pv * n as f64) - 1.).abs() < 1e-11);
        assert!(water.abs() + gas.abs() < 1e-9);
        assert!(m
            .state
            .iter()
            .all(|s| s.sw.abs() + s.x.abs() < 1e-12 && s.phase == Hydrocarbon::Both));
        let error = profile_error(m, amp);
        assert!(
            error < 1e-7,
            "N={n}, step={}/{steps}, dt={dt}, mode error={error}",
            m.stats.accepted
        );
    };
    let mut discrete = 100.;
    let mut continuum = 100.;
    let mut accepted = Vec::new();
    check(&m, discrete);
    for _ in 0..steps {
        m.begin_step();
        // Model::step accepts exactly its argument or rejects the trial.
        assert!(
            m.step(dt, &opt).is_some(),
            "N={n}, steps={steps}, rejected dt={dt}"
        );
        accepted.push(dt);
        discrete /= 1. + lambda_h * dt;
        continuum /= 1. + lambda * dt;
        check(&m, discrete);
    }
    assert_eq!(m.stats.accepted, steps);
    let elapsed = accepted.iter().sum::<f64>();
    (
        profile_error(&m, continuum),
        profile_error(&m, 100. * (-lambda_h * elapsed).exp()),
    )
}

#[test]
fn tpfa_is_second_order_in_space_and_backward_euler_first_order_in_time() {
    for spatial in [true, false] {
        let mut previous = None;
        for size in [8, 16, 32, 64] {
            let (n, steps) = if spatial { (size, 8) } else { (32, size) };
            let (space, time) = errors(n, steps);
            let (error, expected) = if spatial { (space, 2.) } else { (time, 1.) };
            if let Some(coarse) = previous {
                let ratio: f64 = coarse / error;
                let order = ratio.log2();
                eprintln!("N={n}, steps={steps}, RMS error={error:e} psi, order={order:.5}");
                assert!(
                    (order - expected).abs() < 0.1,
                    "N={n}, steps={steps}, error={error}, order={order}, expected {expected}"
                );
            }
            previous = Some(error);
        }
    }
}
