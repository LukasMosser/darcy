//! Native, versioned, report-boundary METRIC checkpoints. The deck recreates
//! static properties and the schedule. The file contains accepted history only.
//! Input-derived dimensions bound reads, including when the file is corrupt.
use super::{
    wells::Interval, Breakthrough, HistoryOptions, Hydrocarbon, Input, Model, State, Tracer, V,
};
use std::{
    fs::{self, File},
    hash::{DefaultHasher, Hash, Hasher},
    io::{self, BufReader, BufWriter, Error, Read, Write},
    path::Path,
};

const ORIGINAL: u64 = u64::from_le_bytes(*b"DRCMET02");
const MAGIC: u64 = u64::from_le_bytes(*b"DRCMET03");

// These fingerprints detect accidental mismatches within a build. They do
// not authenticate untrusted input. Sort all maps before hashing.
pub(super) fn fingerprints(input: &Input, schedule: &[Interval], run: &HistoryOptions) -> Vec<u64> {
    if run.restart.is_none() && run.checkpoint.is_none() {
        return vec![];
    }
    let mut h = DefaultHasher::new();
    input.dims.hash(&mut h);
    let mut arrays: Vec<_> = input.arrays.iter().collect();
    arrays.sort_unstable_by_key(|&(key, _)| key);
    for (name, values) in arrays {
        name.hash(&mut h);
        values.len().hash(&mut h);
        for x in values {
            x.to_bits().hash(&mut h);
        }
    }
    let mut keywords: Vec<_> = input
        .keywords
        .iter()
        .filter(|(k, _)| *k != "RESTART")
        .collect();
    keywords.sort_unstable_by_key(|&(key, _)| key);
    keywords.hash(&mut h);
    // Include controls, all completion factors and the schedule prefix.
    // Interval's nested maps are ordered. Future controls may change.
    schedule
        .iter()
        .take(run.checkpoint_at.unwrap_or(schedule.len()))
        .map(|interval| {
            format!("{interval:?}").hash(&mut h);
            h.finish()
        })
        .collect()
}

fn graph_id(model: &Model) -> u64 {
    let mut h = DefaultHasher::new();
    model.sys.row.hash(&mut h);
    model.sys.col.hash(&mut h);
    h.finish()
}

pub(super) struct Progress {
    pub initial: V,
    pub day: f64,
    pub completed: usize,
    pub stop: usize,
    pub proposal: Option<f64>,
    pub produced: V,
    pub injected: V,
    pub plume: Breakthrough,
    pub exchange: Option<super::eclipse::Exchange>,
    ids: Vec<u64>,
    species: Vec<String>,
    replace: bool,
}

impl Progress {
    pub fn new(
        model: &mut Model,
        ids: Vec<u64>,
        schedule: &[Interval],
        run: &HistoryOptions,
        exchange: Option<super::eclipse::Exchange>,
    ) -> Result<Self, String> {
        let stop = run.checkpoint_at.unwrap_or(schedule.len());
        if stop == 0 || stop > schedule.len() || run.checkpoint_every == Some(0) {
            return Err("invalid checkpoint interval or stop date".into());
        }
        let mut replace = false;
        if let Some(path) = &run.checkpoint {
            replace = run.restart.as_ref() == Some(path);
            if !replace && path.try_exists().map_err(|e| e.to_string())? {
                return Err(format!("checkpoint {} already exists", path.display()));
            }
            model.sys.retain_amg_seed();
        } else if run.checkpoint_every.is_some()
            || (run.checkpoint_at.is_some() && run.unrst.is_none())
        {
            return Err("checkpoint timing requires a checkpoint output path".into());
        }
        let mut progress = Self {
            initial: model.inventory(),
            day: 0.,
            completed: 0,
            stop,
            proposal: None,
            produced: V::default(),
            injected: V::default(),
            plume: Breakthrough::default(),
            ids,
            species: vec![],
            replace,
            exchange: None,
        };
        if run.restart.is_some() || run.checkpoint.is_some() {
            progress.species = schedule[0]
                .tracer_names()
                .filter(|&n| n != "SEA")
                .map(String::from)
                .collect();
        }
        if let Some(path) = &run.restart {
            progress
                .restore(path, model, schedule)
                .map_err(|e| format!("invalid restart {}: {e}", path.display()))?;
        }
        if let Some(mut exchange) = exchange {
            exchange.restore(&mut progress, model, schedule)?;
            if model.tracer.injected > 0. && progress.plume.dt.is_none() {
                progress.plume.dt = Some(run.tracer_max_dt);
            }
            progress.exchange = run.unrst.as_ref().map(|_| exchange);
        }
        #[cfg(feature = "cuda")]
        if matches!(run.backend, super::Backend::Gpu | super::Backend::GpuVerify)
            && model.tracer.injected > 0.
        {
            model
                .device
                .as_ref()
                .unwrap()
                .restore_tracer(&model.tracer.mass)?;
        }
        Ok(progress)
    }

    pub fn checkpoint(&mut self, model: &Model, run: &HistoryOptions) -> Result<(), String> {
        if let (Some(exchange), Some(path)) = (&self.exchange, &run.unrst) {
            if self.completed == self.stop {
                exchange
                    .write(path, self, model)
                    .map_err(|e| format!("Eclipse output {}: {e}", path.display()))?;
            }
        }
        let Some(path) = &run.checkpoint else {
            return Ok(());
        };
        if self.completed != self.stop
            && !run
                .checkpoint_every
                .is_some_and(|n| self.completed.is_multiple_of(n))
        {
            return Ok(());
        }
        self.publish(path, model)
            .map_err(|e| format!("checkpoint {}: {e}", path.display()))?;
        self.replace = true;
        Ok(())
    }

    fn publish(&self, path: &Path, model: &Model) -> io::Result<()> {
        // Never truncate the last good checkpoint on ENOSPC, cancellation,
        // or an unsuccessful solve. The temporary file is on the same volume.
        let mut tmp = path.as_os_str().to_owned();
        tmp.push(format!(".{}.tmp", std::process::id()));
        let file = File::create_new(&tmp)?;
        let result = self.save(file, model).and_then(|()| {
            if self.replace {
                fs::rename(&tmp, path)
            } else {
                fs::hard_link(&tmp, path)
            }
        });
        if !self.replace || result.is_err() {
            let _ = fs::remove_file(tmp);
        }
        result
    }

    fn save(&self, file: File, m: &Model) -> io::Result<()> {
        let mut w = Writer(BufWriter::new(file), DefaultHasher::new());
        w.word(MAGIC)?;
        w.word(self.completed as u64)?;
        w.word(self.ids[self.completed - 1])?;
        w.numbers([
            self.day,
            self.proposal.unwrap(),
            self.plume.dt.unwrap_or(0.),
            self.plume.concentration,
        ])?;
        w.numbers(self.produced.0)?;
        w.numbers(self.injected.0)?;
        for (i, s) in m.state.iter().enumerate() {
            w.word(match s.phase {
                Hydrocarbon::Both => 0,
                Hydrocarbon::Oil => 1,
                Hydrocarbon::Gas => 2,
            })?;
            w.numbers([s.p, s.sw, s.x])?;
            w.numbers(m.laws.extrema(i))?;
            // Preserve the exact component masses and field-average inputs
            // from the accepted assembly, including CUDA rounding.
            let props = &m.props[i];
            w.numbers(props.mass.map(|v| v.0))?;
            w.numbers([props.rs.0, props.rv.0])?;
        }
        for well in &m.wells {
            w.numbers([
                well.bhp,
                well.target,
                self.plume.flowing.get(&well.name).copied().unwrap_or(-1.),
            ])?;
            w.numbers(well.q)?;
            for p in &well.perf {
                w.numbers([p.head])?;
                w.numbers(p.q)?;
            }
        }
        w.tracer(&m.tracer)?;
        for name in &self.species {
            let tracer = m.tracer.others.get(name);
            w.word(u64::from(tracer.is_some()))?;
            if let Some(t) = tracer {
                w.tracer(t)?;
            }
        }
        let seed = m.sys.amg_seed().unwrap_or_default();
        w.word(seed.len() as u64)?;
        if !seed.is_empty() {
            w.word(graph_id(m))?;
            w.numbers(seed.iter().copied())?;
        }
        w.0.write_all(&w.1.finish().to_le_bytes())?;
        w.0.flush()?;
        w.0.get_ref().sync_all()
    }

    fn restore(&mut self, path: &Path, m: &mut Model, schedule: &[Interval]) -> io::Result<()> {
        let mut r = Reader(BufReader::new(File::open(path)?), DefaultHasher::new());
        let version = r.word()?;
        if !matches!(version, MAGIC | ORIGINAL) {
            return Err(Error::other("expected a native Darcy METRIC checkpoint"));
        }
        let count = r.word()?;
        if count == 0 || count >= self.stop as u64 {
            return Err(Error::other(
                "restart report must precede the requested stop",
            ));
        }
        self.completed = count as usize;
        let previous = &schedule[self.completed - 1];
        if r.word()? != self.ids[self.completed - 1] || r.number()? != previous.days {
            return Err(Error::other(
                "deck or schedule differs through the restart report",
            ));
        }
        self.day = previous.days;
        let proposal = r.number()?;
        let cap = r.nonnegative()?;
        if proposal <= 0. {
            return Err(Error::other("invalid timestep proposal"));
        }
        self.proposal = Some(proposal);
        self.plume.dt = (cap > 0.).then_some(cap);
        self.plume.concentration = r.nonnegative()?;
        self.produced = V(r.triple()?);
        self.injected = V(r.triple()?);
        for (i, state) in m.state.iter_mut().enumerate() {
            let phase = match r.word()? {
                0 => Hydrocarbon::Both,
                1 => Hydrocarbon::Oil,
                2 => Hydrocarbon::Gas,
                _ => return Err(Error::other("invalid phase flag")),
            };
            *state = State {
                p: r.number()?,
                sw: r.nonnegative()?,
                x: r.nonnegative()?,
                phase,
            };
            let [oil, gas] = [r.nonnegative()?, r.nonnegative()?];
            let sg = state.sg();
            if state.p <= 0.
                || state.sw > 1.
                || state.sw + sg > 1. + 1e-12
                || oil > 1.
                || gas > 1.
                || oil + 1e-12 < 1. - state.sw - sg
                || gas + 1e-12 < sg
            {
                return Err(Error::other(format!("invalid reservoir state at cell {i}")));
            }
            m.laws.restore_extrema(i, [oil, gas]);
            let mut props = m.laws.eval(i, *state);
            for mass in &mut props.mass {
                mass.0 = r.number()?;
            }
            props.rs.0 = r.number()?;
            props.rv.0 = r.number()?;
            m.props[i] = props;
        }
        // Controls, well order, completion order and well status are already
        // checked against the schedule prefix. The next interval calls inherit.
        m.wells.clone_from(&previous.wells);
        for well in &mut m.wells {
            well.bhp = r.number()?;
            well.target = r.number()?;
            let sample = r.number()?;
            if sample >= 0. {
                self.plume.flowing.insert(well.name.clone(), sample);
            } else if sample != -1. {
                return Err(Error::other("invalid breakthrough sample"));
            }
            well.q = r.triple()?;
            for p in &mut well.perf {
                p.head = r.number()?;
                p.q = r.triple()?;
            }
        }
        r.tracer(&mut m.tracer, version)?;
        for name in &self.species {
            match r.word()? {
                0 => {}
                1 => {
                    let mut t = Tracer::new(m.state.len());
                    r.tracer(&mut t, version)?;
                    m.tracer.others.insert(name.clone(), t);
                }
                _ => return Err(Error::other("invalid tracer flag")),
            }
        }
        let size = r.word()?;
        let mut seed = vec![];
        if size > 0 {
            // A different future completion graph can have a different
            // sparsity pattern. In that case rebuild CPR on the next solve.
            let keep = r.word()? == graph_id(m) && size == m.sys.col.len() as u64;
            if size > (m.state.len() as u64).pow(2) {
                return Err(Error::other("invalid pressure coefficient count"));
            }
            for _ in 0..size {
                let value = r.number()?;
                if keep {
                    seed.push(value);
                }
            }
        }
        let mut checksum = [0; 8];
        r.0.read_exact(&mut checksum)?;
        if u64::from_le_bytes(checksum) != r.1.finish() || r.0.read(&mut [0])? != 0 {
            return Err(Error::other("checksum mismatch or trailing data"));
        }
        if !seed.is_empty() {
            m.sys.restore_amg(seed).map_err(Error::other)?;
        }
        Ok(())
    }
}

struct Writer(BufWriter<File>, DefaultHasher);
impl Writer {
    fn word(&mut self, value: u64) -> io::Result<()> {
        let bytes = value.to_le_bytes();
        self.1.write(&bytes);
        self.0.write_all(&bytes)
    }
    fn numbers(&mut self, values: impl IntoIterator<Item = f64>) -> io::Result<()> {
        for x in values {
            if !x.is_finite() {
                return Err(Error::other("cannot checkpoint nonfinite values"));
            }
            self.word(x.to_bits())?;
        }
        Ok(())
    }
    fn tracer(&mut self, t: &Tracer) -> io::Result<()> {
        self.numbers([t.injected, t.produced, t.opening_balance, t.crossflow_loss])?;
        self.numbers(t.mass.iter().copied())?;
        self.numbers(t.concentration.iter().copied())
    }
}

struct Reader(BufReader<File>, DefaultHasher);
impl Reader {
    fn word(&mut self) -> io::Result<u64> {
        let mut bytes = [0; 8];
        self.0.read_exact(&mut bytes)?;
        self.1.write(&bytes);
        Ok(u64::from_le_bytes(bytes))
    }
    fn number(&mut self) -> io::Result<f64> {
        let value = f64::from_bits(self.word()?);
        if !value.is_finite() {
            return Err(Error::other("nonfinite value"));
        }
        Ok(value)
    }
    fn nonnegative(&mut self) -> io::Result<f64> {
        let x = self.number()?;
        if x < 0. {
            return Err(Error::other("unexpected negative value"));
        }
        Ok(x)
    }
    fn triple(&mut self) -> io::Result<[f64; 3]> {
        Ok([self.number()?, self.number()?, self.number()?])
    }
    fn tracer(&mut self, t: &mut Tracer, version: u64) -> io::Result<()> {
        t.injected = self.nonnegative()?;
        t.produced = self.nonnegative()?;
        t.opening_balance = if version == ORIGINAL {
            0.
        } else {
            self.number()?
        };
        t.crossflow_loss = if version == ORIGINAL {
            0.
        } else {
            self.nonnegative()?
        };
        for x in t.mass.iter_mut().chain(&mut t.concentration) {
            *x = self.nonnegative()?;
        }
        let error = t.mass.iter().sum::<f64>() + t.produced + t.crossflow_loss
            - t.injected
            - t.opening_balance;
        if !error.is_finite() || error.abs() > 1e-9 * t.injected.max(1.) {
            return Err(Error::other("tracer imbalance"));
        }
        Ok(())
    }
}
