use super::{simulate, HistoryOptions, Options, Solution};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

pub(super) struct Case(pub(super) PathBuf);
impl Case {
    pub(super) fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "darcy-ecl-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).unwrap();
        let deck = include_str!("../corner.DATA")
            .replace(
                "METRIC",
                "METRIC\nSTART\n 27 FEB 2000 /\nWELLDIMS\n 2 4 6 4 /\nTRACERS\n 1* 4 /",
            )
            .replace(
                "PROPS",
                "PROPS\nSCALECRS\n YES /\nTRACER\n DYE WAT /\n SEA WAT /\n/",
            )
            .replace("50 0 /", "50 0.001 /")
            .replace(
                "SCHEDULE\nEND",
                "SCHEDULE
WELSPECS
 P PROD 1 1 1* OIL /
 I INJ 2 1 1* WATER /
/
GRUPTREE
 PROD FIELD /
 INJ FIELD /
/
COMPDAT
 P 1 1 1 2 OPEN 1* 1.5 /
 I 2 1 2 3 OPEN 1* 1.5 /
/
WCONHIST
 P OPEN RESV 0.1 0.01 1 /
/
WCONINJE
 I WATER OPEN RATE 0.1 1* 80 /
/
WTRACER
 I SEA 0.25 /
 I DYE 0.125 /
/
DATES
 28 FEB 2000 /
 29 FEB 2000 /
/
WCONINJE
 I WATER OPEN RATE 0 1* 80 /
/
DATES
 1 MAR 2000 /
/
WCONINJE
 I WATER OPEN RATE 0.1 1* 80 /
/
DATES
 2 MAR 2000 /
/
END",
            );
        fs::write(dir.join("CASE.DATA"), deck).unwrap();
        Self(dir)
    }
    pub(super) fn deck(&self) -> PathBuf {
        self.0.join("CASE.DATA")
    }
    pub(super) fn export(&self, name: &str, n: usize) -> PathBuf {
        let out = self.0.join(name);
        run(
            &self.deck(),
            HistoryOptions {
                checkpoint_at: Some(n),
                unrst: Some(out.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        out
    }
}
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(super) fn run(deck: &Path, mut options: HistoryOptions) -> Result<Solution, String> {
    options.intervals = usize::MAX;
    options.reports_only = true;
    simulate(deck, &Options::default(), &options)
}

pub(super) fn restart(path: &Path, n: usize) -> HistoryOptions {
    HistoryOptions {
        eclipse_restart: Some((path.to_owned(), n)),
        ..Default::default()
    }
}

pub(super) fn offset(data: &[u8], name: &[u8; 8]) -> usize {
    data.windows(8).position(|w| w == name).unwrap() + 24
}

fn word(bytes: &[u8], pos: usize) -> usize {
    u32::from_be_bytes(bytes[pos..pos + 4].try_into().unwrap()) as usize
}

// These small exports use one Fortran payload block per keyword. Verify its
// boundaries and derive the element size from the actual byte and item counts.
pub(super) fn injector_windows(bytes: &[u8], key: &[u8; 8], index: usize) -> (usize, usize) {
    let header = offset(bytes, b"INTEHEAD");
    let h = |i: usize| word(bytes, header + 4 * i);
    let nw = h(16);
    let capacity = h(17);
    let width = h(index);
    let zw = offset(bytes, b"ZWEL    ");
    let well = (0..nw)
        .find(|&j| {
            let p = zw + 8 * j * h(27);
            &bytes[p..p + 8] == b"I       "
        })
        .unwrap();
    assert_eq!(
        word(bytes, offset(bytes, b"IWEL    ") + 4 * (well * h(24) + 4)),
        2
    );
    assert!(capacity >= 2);
    let start = offset(bytes, key);
    let count = word(bytes, start - 16);
    let len = word(bytes, start - 4);
    assert_eq!(count, nw * capacity * width);
    assert_eq!(word(bytes, start + len), len);
    assert_eq!(len % count, 0);
    let size = len / count;
    assert_eq!(size, if key == b"XCON    " { 8 } else { 4 });
    let stride = width * size;
    (start + well * capacity * stride, stride)
}

impl Case {
    pub(super) fn permute_injector(&self, original: &Path) -> PathBuf {
        let mut bytes = fs::read(original).unwrap();
        let (ic, ci) = injector_windows(&bytes, b"ICON    ", 32);
        for (slot, layer) in [(ic, 2), (ic + ci, 3)] {
            assert_eq!([1, 2, 3].map(|i| word(&bytes, slot + 4 * i)), [2, 1, layer]);
            assert_eq!(word(&bytes, slot + 20), 1);
        }
        let (xc, cx) = injector_windows(&bytes, b"XCON    ", 34);
        let values = |start: usize| {
            [0, 1, 2, 34].map(|i| {
                let p = start + 8 * i;
                f64::from_be_bytes(bytes[p..p + 8].try_into().unwrap())
            })
        };
        assert_ne!(values(xc), values(xc + cx), "indistinguishable completions");
        for (key, index) in [(b"ICON    ", 32), (b"SCON    ", 33), (b"XCON    ", 34)] {
            if index == 33 && !bytes.windows(8).any(|w| w == key) {
                continue;
            }
            let (start, width) = injector_windows(&bytes, key, index);
            bytes[start..start + 2 * width].rotate_left(width);
        }
        let path = self.0.join("SWAPPED.UNRST");
        fs::write(&path, bytes).unwrap();
        path
    }
}
