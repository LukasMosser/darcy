use darcy::{
    deck::{read_deck, AquiferKind, Tuning},
    output, simulate, Options,
};

fn tight() -> Options {
    Options {
        cnv: 1e-12,
        balance: 1e-12,
        ..Options::default()
    }
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 2e-8, "{a} vs {b}");
}

#[test]
fn finite_aquifer_matches_independent_water_cell_balance() {
    let d = read_deck("tests/aquifer.DATA").unwrap();
    let mut rows = vec![];
    let stats = simulate(&d, &tight(), |row| rows.push(row)).unwrap();
    assert_eq!((stats.accepted, stats.rejected), (3, 0));
    assert!(stats.inventory_error[1].abs() < 3e-12);
    assert_eq!(rows.len(), 3);
    let mut total = 0.;
    for (row, dt) in rows.iter().zip(d.tstep) {
        // Independent closed-form solution for a water-filled cell.
        // Reservoir volume change is u + 0.00005 u² for u = p - 2000.
        // Tank depletion integrated over dt equals k * (p_a - p).
        let k = 100. * (1. - (-0.008 * dt).exp());
        let rhs = total + k * (200. - total / 100.);
        let u = 2. * rhs / (1. + k + ((1. + k).powi(2) + 0.0002 * rhs).sqrt());
        let new_total = u + 0.00005 * u * u;
        let a = row.aquifers[0];
        close(row.pressure, 2000. + u);
        close(a.rate, (new_total - total) / dt);
        close(a.total, new_total);
        close(a.pressure, 2200. - new_total / 100.);
        assert_eq!(row.injected, [0.; 3]);
        assert_eq!(row.produced, [0.; 3]);
        total = new_total;
    }
    let mut csv = vec![];
    output::csv(&mut csv, &rows).unwrap();
    assert!(String::from_utf8(csv)
        .unwrap()
        .contains(",AAQP_1,AAQR_1,AAQT_1"));
}

#[test]
fn signed_reverse_flow_counts_only_accepted_steps() {
    let mut d = read_deck("tests/aquifer.DATA").unwrap();
    let AquiferKind::Fetkovich { pressure, .. } = &mut d.aquifers[0].kind else {
        unreachable!()
    };
    *pressure = Some(1800.);
    d.tuning = Some(Tuning {
        max_newton: 2,
        ..Tuning::default()
    });
    let stats = simulate(&d, &tight(), |row| {
        let a = row.aquifers[0];
        assert!(a.rate < 0. && a.pressure > 1800.);
        close(a.pressure, 1800. - a.total / 100.);
        let u = row.pressure - 2000.;
        assert!((u + 0.00005 * u * u - a.total).abs() < 1e-6);
    })
    .unwrap();
    assert!(stats.rejected > 0);
    assert!(stats.inventory_error[1].abs() < 1e-10);
}

#[test]
fn default_pressure_accounts_for_water_head_and_capillary_pressure() {
    let mut d = read_deck("tests/aquifer.DATA").unwrap();
    let AquiferKind::Fetkovich {
        depth, pressure, ..
    } = &mut d.aquifers[0].kind
    else {
        unreachable!()
    };
    *pressure = None;
    *depth = 4856.;
    for row in &mut d.swof {
        row[3] = 8.;
    }
    simulate(&d, &tight(), |row| {
        close(row.aquifers[0].pressure, 2000. - 8. - 64.);
        close(row.aquifers[0].total, 0.);
        close(row.pressure, 2000.);
    })
    .unwrap();
}

#[cfg(feature = "cuda")]
#[test]
fn cuda_rejects_analytical_aquifers_before_device_launch() {
    let d = read_deck("tests/aquifer.DATA").unwrap();
    assert!(!darcy::accelerated::supports(&d));
    let err = darcy::blackoil::simulate(&d, &tight(), |_| {}).unwrap_err();
    assert!(err.contains("aquifer"), "{err}");
}
