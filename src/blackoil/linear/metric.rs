//! Host buffers and synchronous transfers for the METRIC reservoir kernels.
//! The default GPU path transfers controls once per attempt and returns
//! well data on acceptance. The audit path reads back every iterate.
use super::{check, idx, Block, Face, Ptr, Solver, Summary, System, V};
use crate::{
    corner::{
        history::Backend,
        properties::Properties,
        wells::{
            device::{MetricPerf, MetricWell, Packed},
            Interval, Well,
        },
    },
    fluid::{Hydrocarbon, Props, State},
    gpu_fluid::State as DeviceState,
};

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct WellTerm {
    slot: i32,
    row: i32,
    block: Block,
    rhs: V,
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct Values {
    mass: V,
    rs: f64,
    rv: f64,
    water: V,
}

extern "C" {
    fn bo_metric_setup(
        handle: Ptr,
        tables: *const f64,
        length: i32,
        pv: *const f64,
        trans: *const f64,
        gravity: *const f64,
        threshold: *const f64,
        max_terms: i32,
        probes: *const i32,
        count: i32,
        max_wells: i32,
        max_perfs: i32,
    ) -> i32;
    fn bo_metric_controls(
        handle: Ptr,
        wells: *const MetricWell,
        nw: i32,
        perfs: *const MetricPerf,
        np: i32,
    ) -> i32;
    fn bo_metric_rates(
        handle: Ptr,
        wells: *mut MetricWell,
        nw: i32,
        perfs: *mut MetricPerf,
        np: i32,
    ) -> i32;
    fn bo_metric_restore_tracer(handle: Ptr, mass: *const f64, n: i32) -> i32;
    fn bo_metric_tracer(
        handle: Ptr,
        dt: f64,
        reuse: bool,
        gross: bool,
        sources: *const f64,
        nw: i32,
        out: *mut f64,
        n: i32,
    ) -> i32;
    fn bo_metric_begin(handle: Ptr, scanning: *const f64, mass: *const V) -> i32;
    fn bo_metric_assemble(
        handle: Ptr,
        dt: f64,
        state: *const DeviceState,
        terms: *const WellTerm,
        count: i32,
        first: bool,
        out: *mut Summary,
    ) -> i32;
    fn bo_metric_update(handle: Ptr, damping: f64, states: *mut DeviceState, audit: bool) -> i32;
    fn bo_metric_values(handle: Ptr, out: *mut Values, states: *mut DeviceState) -> i32;
    fn bo_metric_copy(handle: Ptr, blocks: *mut Block, rhs: *mut V) -> i32;
}

struct Audit {
    matrix: Vec<Block>,
    rhs: Vec<V>,
}

fn unpack(s: DeviceState) -> Result<State, String> {
    let phase = match s.phase {
        0 => Hydrocarbon::Oil,
        1 => Hydrocarbon::Both,
        2 => Hydrocarbon::Gas,
        phase => return Err(format!("invalid CUDA phase {phase}")),
    };
    Ok(State {
        p: s.p,
        sw: s.sw,
        x: s.x,
        phase,
    })
}

pub(crate) struct Metric {
    pub device_updates: bool,
    pub device_wells: bool,
    pub max_well: f64,
    pub well_solves: usize,
    packed: Packed,
    first: bool,
    pub updates: usize,
    pub max_update: f64,
    upload_state: bool,
    probes: Vec<i32>,
    state: Vec<DeviceState>,
    terms: Vec<WellTerm>,
    history: Vec<f64>,
    values: Vec<Values>,
    audit: Option<Audit>,
    pub calls: usize,
    pub max_matrix: f64,
    pub max_residual: f64,
}

impl Solver {
    pub fn init_metric(
        &mut self,
        sys: &System,
        faces: &[Face],
        laws: &Properties,
        pv: &[f64],
        schedule: &[Interval],
        backend: Backend,
    ) -> Result<(), String> {
        let mut trans = vec![0.; self.nnz];
        let mut gravity = vec![0.; self.nnz];
        let mut threshold = vec![0.; self.nnz];
        for f in faces {
            for (slot, sign) in [(f.ij, 1.), (f.ji, -1.)] {
                trans[slot] += f.trans;
                gravity[slot] = sign * f.gravity;
                threshold[slot] = f.threshold;
            }
        }
        let device_wells = matches!(
            backend,
            Backend::Gpu | Backend::GpuVerify | Backend::GpuHostTracer
        );
        let mut slots = Vec::new();
        let mut max_wells = 0;
        let mut max_perfs = 0;
        for interval in schedule {
            max_wells = max_wells.max(interval.wells.len());
            let mut count = 0;
            for w in &interval.wells {
                count += w.cells().count();
                if !device_wells {
                    for i in w.cells() {
                        slots.extend(w.cells().map(|j| (i, j)));
                    }
                }
            }
            max_perfs = max_perfs.max(count);
        }
        slots.sort_unstable();
        slots.dedup();
        let mut terms = Vec::with_capacity(slots.len());
        for (i, j) in slots {
            terms.push(WellTerm {
                slot: idx(sys.index(i, j))?,
                row: if i == j { idx(i)? } else { -1 },
                ..Default::default()
            });
        }
        // Slots are sorted and unique. Each diagonal identifies one cell
        // in the union of all scheduled well paths, including future wells.
        let probes: Vec<_> = terms
            .iter()
            .filter_map(|t| (t.row >= 0).then_some(t.row))
            .collect();
        let data = laws.pack_metric()?;
        assert_eq!(pv.len(), self.n);
        idx(self.n * 4)?;
        // All input slices are copied by bo_metric_setup. Solver::device
        // owns the allocations, including on partial setup failure.
        unsafe {
            check(bo_metric_setup(
                self.device.0,
                data.as_ptr(),
                idx(data.len())?,
                pv.as_ptr(),
                trans.as_ptr(),
                gravity.as_ptr(),
                threshold.as_ptr(),
                idx(terms.len())?,
                probes.as_ptr(),
                idx(probes.len())?,
                if device_wells { idx(max_wells)? } else { -1 },
                idx(max_perfs)?,
            ))?;
        }
        self.metric = Some(Metric {
            state: vec![DeviceState::default(); self.n],
            device_updates: backend != Backend::GpuAssembly,
            device_wells,
            packed: Packed::default(),
            first: true,
            well_solves: 0,
            max_well: 0.,
            updates: 0,
            max_update: 0.,
            upload_state: true,
            probes,
            terms,
            history: Vec::new(),
            values: vec![Values::default(); self.n],
            audit: (backend == Backend::GpuVerify).then(|| Audit {
                matrix: vec![Block::default(); self.nnz],
                rhs: vec![V::default(); self.n],
            }),
            calls: 0,
            max_matrix: 0.,
            max_residual: 0.,
        });
        Ok(())
    }

    pub fn begin(&mut self, laws: &Properties, mass: &[V]) -> Result<(), String> {
        if let Some(data) = &mut self.metric {
            laws.pack_history(&mut data.history);
            assert_eq!(data.history.len(), 4 * self.n);
            assert_eq!(mass.len(), self.n);
            unsafe {
                check(bo_metric_begin(
                    self.device.0,
                    data.history.as_ptr(),
                    mass.as_ptr(),
                ))?;
            }
        }
        Ok(())
    }

    pub fn restore_tracer(&self, mass: &[f64]) -> Result<(), String> {
        if mass.len() != self.n {
            return Err("invalid tracer restart length".into());
        }
        // The synchronous copy consumes the entire cell slice before returning.
        unsafe {
            check(bo_metric_restore_tracer(
                self.device.0,
                mass.as_ptr(),
                idx(self.n)?,
            ))
        }
    }

    pub fn transport(
        &self,
        dt: f64,
        sources: &[f64],
        reuse: bool,
        gross: bool,
    ) -> Result<Vec<f64>, String> {
        let count = self
            .n
            .checked_add(sources.len())
            .ok_or("tracer size overflow")?;
        idx(count)?;
        let mut result = vec![0.; count];
        // The kernel returns one concentration per cell and active well.
        unsafe {
            check(bo_metric_tracer(
                self.device.0,
                dt,
                reuse,
                gross,
                sources.as_ptr(),
                idx(sources.len())?,
                result.as_mut_ptr(),
                idx(self.n)?,
            ))?;
        }
        Ok(result)
    }

    pub fn start_attempt(&mut self, wells: &[Well]) -> Result<(), String> {
        if let Some(m) = self.metric.as_mut().filter(|m| m.device_wells) {
            m.first = true;
            m.packed.pack(wells)?;
            let p = &m.packed;
            unsafe {
                check(bo_metric_controls(
                    self.device.0,
                    p.wells.as_ptr(),
                    idx(p.wells.len())?,
                    p.perfs.as_ptr(),
                    idx(p.perfs.len())?,
                ))?;
            }
        }
        Ok(())
    }

    pub fn read_wells(&mut self, wells: &mut [Well], audit: bool) -> Result<(), String> {
        let Some(m) = self.metric.as_mut().filter(|m| m.device_wells) else {
            return Ok(());
        };
        let p = &mut m.packed;
        unsafe {
            check(bo_metric_rates(
                self.device.0,
                p.wells.as_mut_ptr(),
                idx(p.wells.len())?,
                p.perfs.as_mut_ptr(),
                idx(p.perfs.len())?,
            ))?;
        }
        if audit {
            m.max_well = m.max_well.max(p.check(wells)?);
        }
        p.unpack(wells)
    }

    pub fn assemble(
        &mut self,
        sys: &System,
        state: &[State],
        dt: f64,
        volume: f64,
    ) -> Result<(f64, f64), String> {
        let data = self.metric.as_mut().unwrap();
        data.calls += 1;
        // Reuse the device state across all successful iterations and steps.
        // A retry explicitly restores the last accepted host state.
        let upload = if data.upload_state {
            assert_eq!(state.len(), self.n);
            for (dst, &s) in data.state.iter_mut().zip(state) {
                *dst = s.into();
            }
            data.state.as_ptr()
        } else {
            std::ptr::null()
        };
        for term in &mut data.terms {
            term.block = sys.a[term.slot as usize];
            if term.row >= 0 {
                term.rhs = sys.rhs[term.row as usize];
            }
        }
        let mut out = Summary::default();
        unsafe {
            check(bo_metric_assemble(
                self.device.0,
                dt,
                upload,
                data.terms.as_ptr(),
                idx(data.terms.len())?,
                data.first,
                &mut out,
            ))?;
        }
        data.first = false;
        data.well_solves += data.packed.wells.len();
        data.upload_state = !data.device_updates;
        if out.bad != 0 {
            return Ok((f64::INFINITY, f64::INFINITY));
        }
        let mb =
            V(std::array::from_fn(|k| out.sum[k] * out.scale[k])).norm() * dt / (volume * volume);
        Ok((out.cnv, mb))
    }

    // A readback is deliberately limited to validation. Compare the complete
    // normalized system, before either backend modifies its Krylov workspace.
    pub fn verify(&mut self, sys: &System, dt: f64, pv: &[f64]) -> Result<(), String> {
        let data = self.metric.as_mut().unwrap();
        let audit = data.audit.as_mut().unwrap();
        unsafe {
            check(bo_metric_copy(
                self.device.0,
                audit.matrix.as_mut_ptr(),
                audit.rhs.as_mut_ptr(),
            ))?;
        }
        for (i, (gpu, cpu)) in audit.rhs.iter().zip(&sys.rhs).enumerate() {
            let error = (*gpu - *cpu).norm() * dt / pv[i];
            if !error.is_finite() || error > 1e-7 {
                return Err(format!(
                    "GPU residual mismatch at active cell {i}: {error:e}, GPU {gpu:?} CPU {cpu:?}"
                ));
            }
            data.max_residual = data.max_residual.max(error);
        }
        for (k, (gpu, cpu)) in audit.matrix.iter().zip(&sys.a).enumerate() {
            for r in 0..3 {
                for c in 0..3 {
                    let (a, b) = (gpu.0[r].0[c], cpu.0[r].0[c]);
                    let error = (a - b).abs() / 1.0_f64.max(b.abs());
                    if !error.is_finite() || error > 1e-7 {
                        return Err(format!(
                            "GPU assembly {} block {k} edge {}->{} ({r},{c}) mismatch {error:e}, GPU {a:e} CPU {b:e}",data.calls,sys.row.partition_point(|v|*v<=k)-1,sys.col[k]
                        ));
                    }
                    data.max_matrix = data.max_matrix.max(error);
                }
            }
        }
        Ok(())
    }
    // In verification mode the host already applied the same correction
    // independently. Compare all primaries and phase flags, then retain the
    // CUDA iterate on both sides for the next assembly check.
    pub fn update(&mut self, state: &mut [State], damping: f64) -> Result<(), String> {
        let data = self.metric.as_mut().unwrap();
        let audit = data.verifying();
        assert_eq!(state.len(), self.n);
        unsafe {
            check(bo_metric_update(
                self.device.0,
                damping,
                data.state.as_mut_ptr(),
                audit,
            ))?;
        }
        data.updates += 1;
        if audit {
            for (i, (host, &v)) in state.iter_mut().zip(&data.state).enumerate() {
                let gpu = unpack(v)?;
                for (actual, expected) in [(gpu.p, host.p), (gpu.sw, host.sw), (gpu.x, host.x)] {
                    let err = (actual - expected).abs() / expected.abs().max(1.);
                    if gpu.phase != host.phase || !err.is_finite() || err > 1e-9 {
                        return Err(format!(
                            "GPU update {} at active cell {i}: GPU {gpu:?} CPU {host:?}",
                            data.updates
                        ));
                    }
                    data.max_update = data.max_update.max(err);
                }
                *host = gpu;
            }
        } else {
            for (&i, &s) in data.probes.iter().zip(&data.state) {
                state[i as usize] = unpack(s)?;
            }
        }
        Ok(())
    }

    pub fn accepted(&mut self, props: &mut [Props], state: &mut [State]) -> Result<(), String> {
        if let Some(data) = &mut self.metric {
            assert_eq!(props.len(), self.n);
            let read_state = data.device_updates && !data.verifying();
            unsafe {
                check(bo_metric_values(
                    self.device.0,
                    data.values.as_mut_ptr(),
                    if read_state {
                        data.state.as_mut_ptr()
                    } else {
                        std::ptr::null_mut()
                    },
                ))?;
            }
            if read_state {
                assert_eq!(state.len(), self.n);
                for (dst, &s) in state.iter_mut().zip(&data.state) {
                    *dst = unpack(s)?;
                }
            }
            for (p, v) in props.iter_mut().zip(&data.values) {
                for (m, value) in p.mass.iter_mut().zip(v.mass.0) {
                    m.0 = value;
                }
                p.rs.0 = v.rs;
                p.rv.0 = v.rv;
                // The passive transport solve uses these accepted flux factors.
                p.pressure[1].0 = v.water.0[0];
                p.rho[1].0 = v.water.0[1];
                p.mob[1].0 = v.water.0[2];
            }
        }
        Ok(())
    }
}

impl Metric {
    pub fn rollback(&mut self) {
        self.upload_state = true;
    }
    pub fn verifying(&self) -> bool {
        self.audit.is_some()
    }
    // The host System doubles as sparse scratch for the small well Schur
    // complements. Clear only the union of their slots and diagonal sources.
    pub fn clear(&self, sys: &mut System) {
        for term in &self.terms {
            sys.a[term.slot as usize] = Block::default();
            if term.row >= 0 {
                sys.rhs[term.row as usize] = V::default();
            }
        }
    }
}
