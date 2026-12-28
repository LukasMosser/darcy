use super::*;
use std::f64::consts::TAU;

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 64. * f64::EPSILON * (1. + expected.abs()),
        "{actual} vs {expected}"
    );
}

fn producer() -> DeckWell {
    DeckWell {
        name: "P".into(),
        phase: "OIL".into(),
        cells: vec![0, 1, 2],
        diameter: 0.5,
        mult: 1.,
        rate: 350.,
        bhp: 2500.,
        ..Default::default()
    }
}

#[test]
fn peaceman_radius_anisotropy_thickness_and_skin() {
    let mut d = crate::deck::read_deck("tests/small.DATA").unwrap();
    let mut w = producer();
    let re = 0.14 * 200_f64.hypot(200.);
    let square = 0.001127116 * TAU * 150. * 40. / (re / 0.25).ln();
    close(connection_index(&d, &w, 0), square);
    d.dx[0] = 120.;
    d.dy[0] = 280.;
    d.permx[0] = 400.;
    d.permy[0] = 25.;
    // Stretched dimensions scale by the fourth root of the permeability ratio.
    let radius = 0.28 * 60_f64.hypot(560.) / 2.5;
    let log = (radius / 0.25).ln();
    let rectangular = 0.001127116 * TAU * 100. * 40. / log;
    close(connection_index(&d, &w, 0), rectangular);
    std::mem::swap(&mut d.dx, &mut d.dy);
    std::mem::swap(&mut d.permx, &mut d.permy);
    close(connection_index(&d, &w, 0), rectangular);
    d.dz[0] *= 2.;
    close(connection_index(&d, &w, 0), 2. * rectangular);
    w.skin = 3.;
    close(
        connection_index(&d, &w, 0),
        2. * rectangular * log / (log + 3.),
    );
    for skin in [-log, -log - 1.] {
        w.skin = skin;
        assert!(
            matches!(Well::new(&d,&w,&[0,1,2]), Err(e) if e.contains("invalid well connection for P"))
        );
    }
}

#[test]
fn explicit_factor_overrides_geometry_and_applies_wpimult_once() {
    let d = crate::deck::read_deck("tests/small.DATA").unwrap();
    let mut w = producer();
    w.wi = 8.;
    w.mult = 0.25;
    for (diameter, skin) in [(0.5, 3.), (1., -100.)] {
        w.diameter = diameter;
        w.skin = skin;
        let well = Well::new(&d, &w, &[0, 1, 2]).unwrap();
        for perf in well.perf {
            close(connection_index(&d, &w, perf.i), 2.);
            close(perf.wi, 2.);
        }
    }
}

fn assemble(well: &mut Well, pressure: [f64; 3]) -> System {
    let mut sys = System::new(vec![vec![0, 1, 2]; 3]);
    let mut props = [Props::default(); 3];
    for p in &mut well.perf {
        let i = p.i;
        p.head = [14., 36., 61.][i];
        props[i].pressure[0] = D(pressure[i] + p.head, V([1., 0., 0.]));
        props[i].mob[0] = c([2., 1., 1.][i]);
    }
    well.assemble(&props, &mut sys);
    sys
}

#[test]
fn rate_elimination_closes_reversed_completions_and_clears_old_derivatives() {
    let deck = crate::deck::read_deck("tests/small.DATA").unwrap();
    let pressures = [3000., 2900., 2600.];
    for cells in [vec![0, 1, 2], vec![2, 0, 1]] {
        let input = DeckWell {
            cells,
            wi: 4.,
            mult: 0.25,
            ..producer()
        };
        let mut well = Well::new(&deck, &input, &[0, 1, 2]).unwrap();
        // Reuse the same perforations across rate, pressure and active-set changes.
        for (rate, limit, bhp, split, dbhp) in [
            (350., 2500., 2850., [300., 50., 0.], [2. / 3., 1. / 3., 0.]),
            (350., 2875., 2875., [250., 25., 0.], [0.; 3]),
            (
                200.09375,
                2500.,
                2899.96875,
                [200.0625, 0.03125, 0.],
                [2. / 3., 1. / 3., 0.],
            ),
            (200., 2500., 2900., [200., 0., 0.], [1., 0., 0.]),
            (
                199.9375,
                2500.,
                2900.03125,
                [199.9375, 0., 0.],
                [1., 0., 0.],
            ),
        ] {
            well.rate = rate;
            well.limit = limit;
            let sys = assemble(&mut well, pressures);
            close(well.bhp, bhp);
            close(well.q.0[0], split.iter().sum());
            for p in &well.perf {
                let i = p.i;
                close(p.dbhp.0[0], dbhp[i]);
                close(p.q.0[0], split[i]);
                assert_eq!(p.q.0, sys.rhs[i].0);
                assert_eq!(&p.q.0[1..], &[0., 0.]);
                let active = if split[i] > 0. { [2., 1., 1.][i] } else { 0. };
                for (j, &sensitivity) in dbhp.iter().enumerate() {
                    let expected = active * (f64::from(i == j) - sensitivity);
                    let block = sys.a[sys.index(i, j)];
                    close(block.0[0].0[0], expected);
                    assert_eq!(&block.0[0].0[1..], &[0., 0.]);
                    assert_eq!(block.0[1].norm() + block.0[2].norm(), 0.);
                }
            }
        }
    }
}
