//! FIELD component conservation before the Newton row scaling.
use super::*;

fn fluid() -> Fluid {
    let mut deck = crate::deck::read_deck("tests/small.DATA").unwrap();
    deck.pvtg = vec![
        vec![1000., 0.02, 3., 0.015],
        vec![4000., 0.10, 0.8, 0.03, 0., 0.72, 0.02],
    ];
    Fluid::new(&deck)
}

#[test]
fn switching_preserves_endpoint_stocks_and_respects_the_ratio_dead_band() {
    use Hydrocarbon::*;
    let f = fluid();
    let p = 2500.;
    let limits = (f.sat_rs(c(p)).0, f.sat_rv(c(p)).0);
    for (phase, limit, sg, direction) in [(Oil, limits.0, 0., 1.), (Gas, limits.1, 0.75, -1.)] {
        let single = State {
            p,
            sw: 0.25,
            x: limit,
            phase,
        };
        let both = State {
            phase: Both,
            x: sg,
            ..single
        };
        let stocks = |s| f.eval(s, f64::INFINITY).mass.map(|v| v.0);
        for (one, two) in stocks(single).into_iter().zip(stocks(both)) {
            assert!(
                (one - two).abs() <= 1e-13 * (1. + one.abs()),
                "{phase:?} {one} vs {two}"
            );
        }
        let threshold = limit + 1e-10;
        for ratio in [
            limit - 1e-9,
            threshold.next_down(),
            threshold,
            threshold.next_up(),
        ] {
            let mut trial = single;
            let excess = update_cell(
                &mut trial,
                V([0., 0., limit - ratio]),
                1.,
                true,
                true,
                |_| limits,
            );
            if ratio > threshold {
                assert_eq!((trial.phase, trial.x), (Both, sg));
                assert_eq!(excess, if phase == Oil { ratio - limit } else { 0. });
            } else {
                assert_eq!(
                    (trial.phase, trial.x, excess),
                    (phase, ratio.min(limit), 0.)
                );
            }
        }
        let mut trial = both;
        update_cell(&mut trial, V::default(), 1., true, true, |_| limits);
        assert_eq!((trial.phase, trial.x), (Both, sg));
        update_cell(
            &mut trial,
            V([0., 0., direction * 1e-8]),
            1.,
            true,
            true,
            |_| limits,
        );
        assert_eq!((trial.phase, trial.x), (phase, limit));
    }
}

fn states() -> [State; 2] {
    [(2420., 0.27, 0.18), (2400., 0.32, 0.26)].map(|(p, sw, x)| State {
        p,
        sw,
        x,
        phase: Hydrocarbon::Both,
    })
}

fn raw(f: &Fluid, cells: [State; 2], i: usize, gravity: f64) -> System {
    let mut sys = System::new(vec![vec![1], vec![0]]);
    let j = 1 - i;
    let face = Face {
        i,
        j,
        ij: sys.index(i, j),
        ji: sys.index(j, i),
        trans: 1.,
        gravity,
        threshold: 0.,
    };
    fluxes::<false>(
        &[face],
        &cells.map(|s| f.eval(s, f64::INFINITY)),
        &mut sys,
        true,
    );
    sys
}

const HEAD: f64 = 100. / 288.;

#[test]
fn countercurrent_components_cancel_globally_but_not_locally() {
    let f = fluid();
    let cells = states();
    let props = cells.map(|s| f.eval(s, f64::INFINITY));
    let [a, b] = &props;
    let [qo, qw, qg] = [0, 1, 2].map(|k| {
        let drop = a.pressure[k].0 - b.pressure[k].0 - HEAD * (a.rho[k].0 + b.rho[k].0);
        drop * if drop > 0. { a.mob[k].0 } else { b.mob[k].0 }
    });
    assert!(qo < 0. && qg > 0. && qw != 0.);
    let expected = [qo + a.rv.0 * qg, qw, qg + b.rs.0 * qo];
    let mut sys = raw(&f, cells, 0, HEAD);
    let reversed = raw(&f, cells, 1, -HEAD);
    for (k, q) in expected.into_iter().enumerate() {
        assert!(
            (sys.rhs[0].0[k] - q).abs() < 1e-12 * (1. + q.abs()),
            "component {k}"
        );
        assert_eq!(sys.rhs[0].0[k], -sys.rhs[1].0[k]);
    }
    for i in 0..2 {
        assert_eq!(sys.rhs[i].0, reversed.rhs[i].0);
        for j in 0..2 {
            let pos = sys.index(i, j);
            assert_eq!(sys.a[pos].0.map(|r| r.0), reversed.a[pos].0.map(|r| r.0));
        }
    }
    let (cnv, mb) = normalize(&mut sys, &props, &[100., 120.], 220., 1., true);
    assert!(cnv.is_finite() && cnv > 0. && mb.abs() < 1e-14);
}

#[test]
fn all_four_raw_blocks_match_centered_differences() {
    let f = fluid();
    let cells = states();
    let base = raw(&f, cells, 0, HEAD);
    for j in 0..2 {
        for (col, h) in [1e-3, 1e-6, 1e-6].into_iter().enumerate() {
            let shifted = |delta: f64| {
                let mut s = cells;
                let cell = &mut s[j];
                *[&mut cell.p, &mut cell.sw, &mut cell.x][col] += delta;
                raw(&f, s, 0, HEAD)
            };
            let (plus, minus) = (shifted(h), shifted(-h));
            for i in 0..2 {
                for row in 0..3 {
                    let fd = (plus.rhs[i].0[row] - minus.rhs[i].0[row]) / (2. * h);
                    let ad = base.a[base.index(i, j)].0[row].0[col];
                    assert!(
                        (ad - fd).abs() <= 1e-6 * (1. + fd.abs()),
                        "row ({i},{row}), column ({j},{col}), h={h}, AD={ad}, FD={fd}"
                    );
                }
            }
        }
    }
}

#[test]
fn potential_tie_uses_first_cell_mobility() {
    let f = fluid();
    let mut cells = states();
    cells[0].p = cells[1].p;
    let base = raw(&f, cells, 0, 0.);
    let h = 1e-5;
    cells[0].p += h;
    let plus = raw(&f, cells, 0, 0.);
    cells[0].p -= 2. * h;
    let minus = raw(&f, cells, 0, 0.);
    for k in 0..3 {
        assert_eq!(base.rhs[0].0[k], 0.);
        let derivative = base.a[base.diag[0]].0[k].0[0];
        let right = plus.rhs[0].0[k] / h;
        let left = -minus.rhs[0].0[k] / h;
        assert!((right - left).abs() > 1e-4);
        assert!(
            (derivative - right).abs() < 1e-6 * (1. + right.abs()),
            "row {k}, h={h}"
        );
    }
}
