//! Big-endian Eclipse Fortran records. A keyword header is one record;
//! numeric payloads comprise blocks of at most 1000 elements, CHAR 105.
use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufRead, BufReader, Read, Write},
    path::Path,
};

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

pub(super) struct Writer<W>(pub W);
impl<W: Write> Writer<W> {
    fn block(&mut self, bytes: &[u8]) -> io::Result<()> {
        let n = (bytes.len() as i32).to_be_bytes();
        self.0.write_all(&n)?;
        self.0.write_all(bytes)?;
        self.0.write_all(&n)
    }

    fn header(&mut self, key: &str, n: usize, kind: &[u8; 4]) -> io::Result<()> {
        if !key.is_ascii() || key.len() > 8 || n > i32::MAX as usize {
            return Err(invalid("invalid Eclipse keyword"));
        }
        let mut header = [b' '; 16];
        header[..key.len()].copy_from_slice(key.as_bytes());
        header[8..12].copy_from_slice(&(n as i32).to_be_bytes());
        header[12..].copy_from_slice(kind);
        self.block(&header)
    }

    pub fn message(&mut self, key: &str) -> io::Result<()> {
        self.header(key, 0, b"MESS")
    }

    pub fn ints(&mut self, key: &str, values: &[i32]) -> io::Result<()> {
        self.header(
            key,
            values.len(),
            if key == "LOGIHEAD" { b"LOGI" } else { b"INTE" },
        )?;
        for slice in values.chunks(1000) {
            self.block(
                &slice
                    .iter()
                    .flat_map(|x| x.to_be_bytes())
                    .collect::<Vec<_>>(),
            )?;
        }
        Ok(())
    }

    pub fn chars(&mut self, key: &str, values: &[&str]) -> io::Result<()> {
        self.header(key, values.len(), b"CHAR")?;
        for slice in values.chunks(105) {
            let mut buf = vec![b' '; 8 * slice.len()];
            for (s, field) in slice.iter().zip(buf.chunks_exact_mut(8)) {
                if !s.is_ascii() || s.len() > 8 {
                    return Err(invalid("Eclipse names must fit eight ASCII bytes"));
                }
                field[..s.len()].copy_from_slice(s.as_bytes());
            }
            self.block(&buf)?;
        }
        Ok(())
    }

    pub fn reals(&mut self, key: &str, values: &[f64], double: bool) -> io::Result<()> {
        self.header(key, values.len(), if double { b"DOUB" } else { b"REAL" })?;
        let mut buf = Vec::with_capacity(8000);
        for slice in values.chunks(1000) {
            buf.clear();
            for &x in slice {
                if !x.is_finite() || (!double && !(x as f32).is_finite()) {
                    return Err(invalid("non-finite Eclipse output"));
                }
                if double {
                    buf.extend(x.to_be_bytes())
                } else {
                    buf.extend((x as f32).to_be_bytes())
                }
            }
            self.block(&buf)?;
        }
        Ok(())
    }
}

#[derive(Default)]
pub(super) struct Report {
    pub ints: HashMap<String, Vec<i32>>,
    pub floats: HashMap<String, Vec<f64>>,
    pub names: HashMap<String, Vec<String>>,
}

impl Report {
    pub fn floats(&self, name: &str, n: usize) -> Result<&[f64], String> {
        self.floats
            .get(name)
            .filter(|v| v.len() == n)
            .map(Vec::as_slice)
            .ok_or_else(|| format!("expected {n} numeric values for {name}"))
    }

    pub fn ints(&self, name: &str, n: usize) -> Result<&[i32], String> {
        self.ints
            .get(name)
            .filter(|v| v.len() == n)
            .map(Vec::as_slice)
            .ok_or_else(|| format!("expected {n} integer values for {name}"))
    }

    // A single UNRST may be many gigabytes. Traverse once without loading
    // unselected dates or large optional fields into memory.
    pub fn read(path: &Path, requested: usize, species: &[String]) -> io::Result<Self> {
        let mut file = BufReader::new(File::open(path)?);
        let mut report = Self::default();
        let mut selection = None;
        let mut start = false;
        let mut end = false;
        let mut total = 0usize;
        let mut block = [0u8; 8000];
        while !file.fill_buf()?.is_empty() {
            let mut h = [0; 24];
            file.read_exact(&mut h)?;
            if h[..4] != 16_i32.to_be_bytes() || h[20..] != h[..4] {
                return Err(invalid("invalid Eclipse keyword record length"));
            }
            let name = std::str::from_utf8(&h[4..12])
                .map_err(|_| invalid("invalid keyword name"))?
                .trim_end();
            let n = u32::from_be_bytes(h[12..16].try_into().unwrap()) as usize;
            let kind = &h[16..20];
            let (width, max) = match kind {
                b"INTE" | b"REAL" | b"LOGI" => (4, 1000),
                b"DOUB" => (8, 1000),
                b"CHAR" => (8, 105),
                b"MESS" if n == 0 => (1, 0),
                [b'C', a, b, c]
                    if a.is_ascii_digit() && b.is_ascii_digit() && c.is_ascii_digit() =>
                {
                    let size = usize::from(a - b'0') * 100
                        + usize::from(b - b'0') * 10
                        + usize::from(c - b'0');
                    if size == 0 {
                        return Err(invalid("invalid character field length"));
                    }
                    (size, 105)
                }
                _ => return Err(invalid("invalid or unsupported Eclipse record type")),
            };
            if n > i32::MAX as usize {
                return Err(invalid("negative record count"));
            }
            if name == "SEQNUM" && (kind != b"INTE" || n != 1) {
                return Err(invalid("invalid SEQNUM"));
            }
            if selection == Some(requested) {
                match name {
                    "STARTSOL" if !start && n == 0 => start = true,
                    "ENDSOL" if start && !end && n == 0 => end = true,
                    "STARTSOL" | "ENDSOL" => return Err(invalid("invalid solution section")),
                    "LGR" => return Err(invalid("local grid refinement is unsupported")),
                    _ => {}
                }
            }
            let solution = matches!(
                name,
                "PRESSURE"
                    | "SWAT"
                    | "SGAS"
                    | "RS"
                    | "RV"
                    | "SOMAX"
                    | "SGMAX"
                    | "THRESHPR"
                    | "PPCW"
            ) || name
                .strip_suffix('F')
                .is_some_and(|t| species.iter().any(|s| s == t));
            let keep = name == "SEQNUM"
                || selection == Some(requested)
                    && (solution
                        || matches!(
                            name,
                            "INTEHEAD"
                                | "DOUBHEAD"
                                | "IWEL"
                                | "XWEL"
                                | "ZWEL"
                                | "ICON"
                                | "XCON"
                                | "XGRP"
                                | "DRCYACT"
                                | "DRCYCTRL"
                                | "DRCYPHAS"
                        ));
            if keep && solution && (!start || end) {
                return Err(invalid("solution vector outside STARTSOL/ENDSOL"));
            }
            if keep {
                total = total.saturating_add(n.saturating_mul(8));
                if total > 768 * 1024 * 1024 {
                    return Err(invalid("selected Eclipse report too large"));
                }
            }
            let mut left = n;
            let mut raw = Vec::new();
            while left > 0 {
                let mut prefix = [0; 4];
                file.read_exact(&mut prefix)?;
                let size = u32::from_be_bytes(prefix) as usize;
                if size == 0 || !size.is_multiple_of(width) || size / width > left.min(max) {
                    return Err(invalid("invalid Eclipse data block size"));
                }
                left -= size / width;
                let mut remaining = size;
                while remaining > 0 {
                    let chunk = remaining.min(block.len());
                    file.read_exact(&mut block[..chunk])?;
                    if keep {
                        raw.extend_from_slice(&block[..chunk]);
                    }
                    remaining -= chunk;
                }
                let mut suffix = [0; 4];
                file.read_exact(&mut suffix)?;
                if prefix != suffix {
                    return Err(invalid("mismatched Eclipse data block length"));
                }
            }
            if !keep {
                continue;
            }
            if name == "SEQNUM" {
                let report_id = u32::from_be_bytes(raw[..].try_into().unwrap()) as usize;
                if report_id > i32::MAX as usize || selection.is_some_and(|prev| prev >= report_id)
                {
                    return Err(invalid("non-increasing SEQNUM"));
                }
                if report_id > requested {
                    break;
                }
                selection = Some(report_id);
                continue;
            }
            if report.ints.contains_key(name)
                || report.floats.contains_key(name)
                || report.names.contains_key(name)
            {
                return Err(invalid("duplicate restart vector"));
            }
            match kind {
                b"INTE" => {
                    report.ints.insert(
                        name.into(),
                        raw.chunks_exact(4)
                            .map(|v| i32::from_be_bytes(v.try_into().unwrap()))
                            .collect(),
                    );
                }
                b"REAL" | b"DOUB" => {
                    let data: Vec<_> = raw
                        .chunks_exact(width)
                        .map(|v| {
                            if width == 4 {
                                f32::from_be_bytes(v.try_into().unwrap()) as f64
                            } else {
                                f64::from_be_bytes(v.try_into().unwrap())
                            }
                        })
                        .collect();
                    if !data.iter().all(|v| v.is_finite()) {
                        return Err(invalid("nonfinite Eclipse value"));
                    }
                    report.floats.insert(name.into(), data);
                }
                b"CHAR" => {
                    let v = raw
                        .chunks_exact(8)
                        .map(|s| {
                            std::str::from_utf8(s)
                                .map(|v| v.trim_end().to_owned())
                                .map_err(|_| invalid("invalid CHAR name"))
                        })
                        .collect::<io::Result<_>>()?;
                    report.names.insert(name.into(), v);
                }
                _ => return Err(invalid("unexpected Eclipse vector type")),
            }
        }
        if selection != Some(requested) {
            return Err(invalid("requested SEQNUM not found"));
        }
        if !end {
            return Err(invalid("missing ENDSOL"));
        }
        Ok(report)
    }
}
