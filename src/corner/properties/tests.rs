use super::*;
use crate::corner::equil::{initialize, tests::layers};

pub(super) fn fixture() -> Input {
    let mut d = layers();
    let row = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    for (key, value) in [
        ("SCALECRS", "YES"),
        ("SATOPTS", "HYSTER"),
        ("EHYSTR", "0.1 0 0.1 * KR"),
    ] {
        d.keywords.insert(key.into(), vec![row(value)]);
    }
    for (key, x) in [
        ("IMBNUM", 1.),
        ("SWCR", 0.18),
        ("SOWCR", 0.13),
        ("SGCR", 0.03),
        ("SOGCR", 0.07),
        ("ISWL", 0.1),
        ("ISWCR", 0.18),
        ("ISOWCR", 0.13),
        ("ISGCR", 0.22),
        ("ISOGCR", 0.07),
    ] {
        d.arrays.insert(key.into(), vec![x; 4]);
    }
    let rows = d.keywords.get_mut("PVTO").unwrap();
    rows[0] = row("0 10 1 2 210 .97 1.8");
    rows[1] = row("100 110 1.15 2.8 210 1.12 2.6");
    let rows = d.keywords.get_mut("PVTG").unwrap();
    rows[0] = row("10 .001 .01 .02 0 .009 .019");
    rows[1] = row("110 .0015 .008 .03 0 .0078 .029");
    d.keywords.get_mut("PVTW").unwrap()[0] = row("50 1 5e-5 1 3e-5");
    d.keywords.get_mut("ROCK").unwrap()[0] = row("50 6e-5");
    d
}

fn setup() -> (Grid, Vec<Initial>, Properties) {
    let d = fixture();
    let grid = Grid::build(&d).unwrap();
    let a = initialize(&d, &grid).unwrap();
    let props = Properties::new(&d, &grid, &a, [0.5, 0.]).unwrap();
    (grid, a, props)
}

#[test]
fn water_only_uses_absolute_pressure_pvto_until_free_gas_appears() {
    let (_, _, props) = setup();
    let mut state = State {
        p: 55.,
        sw: 1.,
        x: 0.,
        phase: Hydrocarbon::Both,
    };
    let f = props.pvt(1);
    let p = c(state.p);
    let rs = f.sat_rs(p);
    let [b, _] = undersaturated_oil(f, p, rs);
    let saturated = f.oil_pvt(p, rs)[0];
    assert!((b.0 - saturated.0).abs() > 1e-5);
    assert!((props.eval(1, state).b[0].0 - b.0).abs() < 1e-12);
    state.sw = 0.9;
    state.x = 0.01;
    assert!((props.eval(1, state).b[0].0 - saturated.0).abs() < 1e-12);
}

#[test]
fn invading_oil_uses_trial_component_ratio_when_dry_gas_disappears() {
    use crate::corner::{equil::tests::dry_layers, history::update_primary};
    let input = dry_layers();
    let grid = Grid::build(&input).unwrap();
    let init = initialize(&input, &grid).unwrap();
    let props = Properties::new(&input, &grid, &init, [0.; 2]).unwrap();
    let water = State {
        p: 50.,
        sw: 1.,
        x: 0.,
        phase: Hydrocarbon::Both,
    };
    let mut s = water;
    // Trial Sw = .999, Sg = -.0001, So = .0011. At 50 bar,
    // saturated Rs = 40, 1/Bo = 1 and 1/Bg = 140.
    update_primary(
        &props,
        0,
        &mut s,
        V([0., 0.001, 0.0001]),
        1.,
        V([0., 1., 0.]),
    );
    assert_eq!(s.phase, Hydrocarbon::Oil);
    assert!((s.x - (40. - 140. / 11.)).abs() < 1e-10);
    let mut s = water;
    update_primary(
        &props,
        0,
        &mut s,
        V([0., 0.001, 0.001]),
        1.,
        V([0., 1., 0.]),
    );
    assert_eq!(s.x, 0.);
}

#[test]
fn initial_pressure_and_component_volumes_survive_primary_conversion() {
    let (grid, a, props) = setup();
    for (i, init) in a.iter().enumerate() {
        let s = primary(init);
        let values = props.eval(i, s);
        let pv = grid.cells[i].pv;
        assert!((pv * props.pv_mult(i, s.p) - init.pore_volume).abs() < 1e-10);
        assert!((values.pressure[1].0 - init.water_pressure).abs() < 1e-10);
        let mass = [
            init.oil + init.vaporized_oil,
            init.water,
            init.free_gas + init.dissolved_gas,
        ];
        for (m, expected) in values.mass.into_iter().zip(mass) {
            assert!((pv * m.0 - expected).abs() < 1e-10);
        }
    }
    let water = primary(&a[2]);
    assert_eq!(water.phase, Hydrocarbon::Both);
    assert!(props.eval(2, water).mass[2].1 .0[2] > 0.);
}

fn fields(v: Props) -> impl Iterator<Item = D> {
    v.pressure
        .into_iter()
        .chain(v.rho)
        .chain(v.b)
        .chain(v.mob)
        .chain([v.rs, v.rv])
        .chain(v.mass)
}

#[test]
fn metric_jacobians_match_finite_differences_in_all_phase_states() {
    let (_, _, props) = setup();
    for (phase, x) in [
        (Hydrocarbon::Both, 0.18),
        (Hydrocarbon::Oil, 12.),
        (Hydrocarbon::Gas, 0.0008),
    ] {
        let s = State {
            p: 61.,
            sw: 0.285,
            x,
            phase,
        };
        let dx = if phase == Hydrocarbon::Gas {
            1e-8
        } else {
            1e-6
        };
        for (col, eps) in [1e-4, 1e-6, dx].into_iter().enumerate() {
            let offset = |h| {
                let mut trial = s;
                *[&mut trial.p, &mut trial.sw, &mut trial.x][col] += h;
                fields(props.eval(1, trial))
            };
            for (k, (exact, (hi, lo))) in offset(0.).zip(offset(eps).zip(offset(-eps))).enumerate()
            {
                let fd = (hi.0 - lo.0) / (2. * eps);
                let derivative = exact.1 .0[col];
                assert!(
                    (derivative - fd).abs() <= 1e-5 * fd.abs().max(1.),
                    "{phase:?} field {k}, column {col}: AD {derivative}, finite difference {fd}"
                );
            }
        }
    }
}

#[test]
fn only_accepted_saturations_change_scanning_curves_and_vappars() {
    let (_, _, mut props) = setup();
    let a = State {
        p: 55.,
        sw: 0.26,
        x: 0.20,
        phase: Hydrocarbon::Both,
    };
    let b = State { x: 0.32, ..a };
    let dry = props.eval(1, a);
    let turn = props.eval(1, b);
    assert_eq!(props.eval(1, a).mob[2].0, dry.mob[2].0);
    props.accept(1, b);
    assert_eq!(props.eval(1, b).mob[2].0, turn.mob[2].0);
    assert!(props.eval(1, a).mob[2].0 < dry.mob[2].0);
    let before = props.rv_sat(1, a.p, 0.6);
    let oil = State {
        sw: 0.20,
        x: 12.,
        phase: Hydrocarbon::Oil,
        ..a
    };
    props.eval(1, oil);
    assert_eq!(props.rv_sat(1, a.p, 0.6), before);
    props.accept(1, oil);
    let expected = props.pvt(1).sat_rv(c(a.p)).0 * (0.6_f64 / 0.8).sqrt();
    assert!((props.rv_sat(1, a.p, 0.6) - expected).abs() < 1e-12);
    assert!(props.rv_sat(1, a.p, 0.6) < before);
}

#[test]
fn incompatible_hysteresis_or_inverted_endpoints_are_rejected() {
    let (grid, a, _) = setup();
    let build = |d: &Input| Properties::new(d, &grid, &a, [0.; 2]);
    let mut d = fixture();
    d.keywords.get_mut("EHYSTR").unwrap()[0][1] = "2".into();
    assert!(build(&d).is_err());
    d.keywords.remove("SATOPTS");
    d.keywords.remove("EHYSTR");
    d.arrays.remove("IMBNUM");
    assert!(build(&d).is_ok());
    d.arrays.get_mut("SWCR").unwrap()[0] = 0.99;
    assert!(build(&d).is_err());
}

#[test]
fn tolcrit_normalizes_source_knots_before_endpoint_scaling() {
    let mut d = fixture();
    for (name, pc) in [("SWOF", "1e-8"), ("SGOF", "0")] {
        let row = format!("0 0 1 {pc} .15 1e-6 .9 {pc} .6 .3 2e-6 0 .8 .6 9e-8 0 1 1 0 0");
        d.keywords.insert(
            name.into(),
            vec![row.split_whitespace().map(str::to_owned).collect()],
        );
    }
    let load = |d: &Input| {
        let t = Tables::fluid_tables(d).unwrap();
        Curves::new(&t.swof[0], &t.sgof[0]).unwrap()
    };
    let curves = load(&d);
    assert_eq!(curves.ends.swcr, 0.15);
    assert_eq!(curves.ends.sgcr, 0.15);
    assert_eq!(curves.ends.sowcr, 1. - 0.8);
    assert_eq!(curves.ends.sogcr, 1. - 0.8);
    assert_eq!(curves.ow.0[1].1, [0., 0.9, 1e-8]);
    assert_eq!(curves.go.0[2].1[1], 2e-6);
    assert_eq!(curves.go.0[3].1[1], 0.);
    // Small interpolated values remain mobile between retained knots.
    let interpolated = curves.ow.eval(c(0.75), true)[1].0;
    assert!((interpolated - 5e-7).abs() < 1e-18);
    for arg in ["*", "1D-6", "5e-7"] {
        d.keywords.insert("TOLCRIT".into(), vec![vec![arg.into()]]);
        let selected = load(&d);
        assert_eq!(selected.ends.sowcr, curves.ends.sowcr);
        assert_eq!(selected.ends.swcr, if arg == "5e-7" { 0. } else { 0.15 });
    }
    d.keywords.insert("TOLCRIT".into(), vec![vec!["0".into()]]);
    let raw = load(&d);
    assert_eq!(raw.ends.swcr, 0.);
    assert_eq!(raw.ends.sowcr, 0.);
    assert_eq!(raw.ow.0[3].1[1], 9e-8);
}

#[test]
fn tolcrit_checks_overrides_before_table_construction() {
    let mut d = fixture();
    for bad in ["-1e-6", "NaN", "1e-6 0"] {
        d.keywords.insert(
            "TOLCRIT".into(),
            vec![bad.split_whitespace().map(str::to_owned).collect()],
        );
        assert!(Tables::fluid_tables(&d).is_err(), "{bad}");
    }
}
