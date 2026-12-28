use super::{DeclarationOrder, Exchange, HistoryOptions, Report};
use crate::{
    corner::{
        history::{simulate, Solution},
        read_all_schedule, Reservoir,
    },
    Options,
};

#[path = "../../../../tests/eclipse/fixture.rs"]
mod fixture;

// The first public continuation row is already a full report later. Inspect
// the restored connections before any new well solve can overwrite them.
#[test]
fn completion_handoff_is_keyed_by_well_and_ijk() {
    let case = fixture::Case::new();
    let original = case.export("SOURCE.UNRST", 1);
    let swapped = case.permute_injector(&original);
    let deck = case.deck();
    let reservoir = Reservoir::read(&deck).unwrap();
    let schedule = read_all_schedule(&deck, &reservoir).unwrap();
    let globals: Vec<_> = reservoir.grid.cells.iter().map(|c| c.global).collect();
    let reference = Report::read(&original, 1, &["DYE".into(), "SEA".into()]).unwrap();
    let h = &reference.ints["INTEHEAD"];
    let width = |i: usize| h[i] as usize;
    let icon = &reference.ints["ICON"];
    let xcon = &reference.floats["XCON"];
    let mut expected = std::collections::BTreeMap::new();
    for j in 0..width(16) {
        let name = &reference.names["ZWEL"][j * width(27)];
        let bhp = reference.floats["XWEL"][j * width(26) + 6];
        for k in 0..width(17) {
            let slot = j * width(17) + k;
            let c = &icon[slot * width(32)..];
            if c[5] > 0 {
                let q = &xcon[slot * width(34)..];
                let key = (name.as_str(), [c[1], c[2], c[3]]);
                assert!(expected
                    .insert(key, (bhp, [q[0], q[1], q[2]], q[34] - bhp))
                    .is_none());
            }
        }
    }
    assert_eq!(expected.len(), 4);
    for path in [original, swapped] {
        let run = HistoryOptions {
            completion_history: true,
            ..fixture::restart(&path, 1)
        };
        let mut reader = Exchange::new(
            &deck,
            &reservoir.input,
            &globals,
            &schedule,
            &run,
            DeclarationOrder::default(),
            None,
        )
        .unwrap()
        .unwrap();
        let (report, _) = reader.source.take().unwrap();
        let mut wells = schedule[0].wells.clone();
        reader
            .restore_wells(&mut wells, &report, &report.ints["INTEHEAD"], &schedule[0])
            .unwrap();
        let mut remaining = expected.clone();
        for w in &wells {
            for (cell, p) in w.cells().zip(&w.perf) {
                let g = globals[cell] as i32;
                let key = (w.name.as_str(), [1 + g % 2, 1, 1 + g / 2]);
                let want = remaining.remove(&key).unwrap();
                assert_eq!((w.bhp, p.q, p.head), want, "{key:?}");
            }
        }
        assert!(remaining.is_empty());
    }
}
