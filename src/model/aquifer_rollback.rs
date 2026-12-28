use super::*;
use crate::deck::{Aquifer, AquiferKind, DeckWell};

fn prepared(d: &Deck) -> Model<'_> {
    let mut m = Model::new(d).unwrap();
    assert!(m.faces.is_empty());
    m.volume = m.pv.iter().sum();
    m.wells.push(Well::new(d, &d.wells[0], &m.local).unwrap());
    m.begin_step();
    m
}

#[test]
fn failed_second_tank_cannot_commit_first_tank_or_well_totals() {
    let mut d = crate::deck::read_deck("tests/aquifer.DATA").unwrap();
    d.nx = 3;
    for a in [
        &mut d.dx,
        &mut d.dy,
        &mut d.dz,
        &mut d.tops,
        &mut d.poro,
        &mut d.permx,
        &mut d.permy,
        &mut d.permz,
        &mut d.pressure,
        &mut d.swat,
        &mut d.sgas,
    ] {
        a.resize(3, a[0]);
    }
    d.actnum = vec![1., 0., 1.];
    d.aquifers.push(Aquifer {
        id: 2,
        connections: vec![(2, 1.)],
        kind: AquiferKind::Fetkovich {
            depth: 5000. - 6750.,
            pressure: Some(1000.),
            storage: 0.001,
            productivity: 0.001,
        },
    });
    d.wells.push(DeckWell {
        name: "I".into(),
        cells: vec![0],
        phase: "WATER".into(),
        injector: true,
        depth: 5000.,
        wi: 1.,
        mult: 1.,
        rate: 1.,
        bhp: 3000.,
        ..Default::default()
    });
    let opt = Options {
        cnv: 1e-11,
        balance: 1e-12,
        ..Default::default()
    };
    let mut m = prepared(&d);
    let old = m.state.clone();
    let initial = m.inventory();
    let ledger = |model: &Model<'_>| {
        model
            .aquifers
            .iter()
            .map(|a| a.accepted)
            .collect::<Vec<_>>()
    };
    let before = ledger(&m);
    assert!(m.step(1., &opt).is_none());
    // Prove rejection happened after the reservoir and both contacts were evaluated.
    let (cnv, mb) = m.assemble(1.);
    assert!(cnv <= opt.cnv && mb <= opt.balance);
    assert!(m.aquifers[0].candidate(1.).unwrap().total > 0.);
    assert!(m.aquifers[1].candidate(1.).is_none());
    assert!(m.aquifers[1].candidate(0.35).is_some());
    assert_eq!(ledger(&m), before);
    assert_eq!(m.stats.accepted, 0);
    assert_eq!(m.injected.0, [0.; 3]);
    assert_eq!(m.produced.0, [0.; 3]);

    // The simulation loop restores state but keeps the accepted accumulation
    // and frozen well heads through the cutback.
    m.state.copy_from_slice(&old);
    let mut fresh = prepared(&d);
    for run in [&mut m, &mut fresh] {
        run.step(0.35, &opt).unwrap();
        assert_eq!(run.stats.accepted, 1);
        assert!((run.injected.0[1] - 0.35).abs() < 1e-12);
        assert_eq!(run.produced.0, [0.; 3]);
        let total = ledger(run)
            .iter()
            .map(|a| {
                assert!(a.pressure > 0. && a.total > 0.);
                assert_eq!(a.total, 0.35 * a.rate);
                a.total
            })
            .sum::<f64>();
        let change = run.inventory() - initial;
        assert!((change.0[1] - total - run.injected.0[1]).abs() <= opt.balance * run.volume);
        assert_eq!([change.0[0], change.0[2]], [0., 0.]);
    }
    assert_eq!(ledger(&m), ledger(&fresh));
    for (a, b) in m.state.iter().zip(&fresh.state) {
        assert_eq!((a.phase, a.p, a.sw, a.x), (b.phase, b.p, b.sw, b.x));
    }
}
