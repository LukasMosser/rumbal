//! Host buffers and synchronous transfers for the METRIC reservoir kernels.
//! Across Newton iterations only primary variables, sparse well terms,
//! convergence counters and the solution update cross the device boundary.
use super::{check, idx, Block, Face, Ptr, Solver, Summary, System, V};
use crate::{
    corner::properties::Properties,
    fluid::{Props, State},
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
    ) -> i32;
    fn bo_metric_begin(handle: Ptr, scanning: *const f64, mass: *const V) -> i32;
    fn bo_metric_assemble(
        handle: Ptr,
        dt: f64,
        state: *const DeviceState,
        terms: *const WellTerm,
        count: i32,
        out: *mut Summary,
    ) -> i32;
    fn bo_metric_values(handle: Ptr, out: *mut Values) -> i32;
    fn bo_metric_copy(handle: Ptr, blocks: *mut Block, rhs: *mut V) -> i32;
}

struct Audit {
    matrix: Vec<Block>,
    rhs: Vec<V>,
}

pub(crate) struct Metric {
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
        slots: &[(usize, usize)],
        verify: bool,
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
        let mut terms = Vec::with_capacity(slots.len());
        for &(i, j) in slots {
            terms.push(WellTerm {
                slot: idx(sys.index(i, j))?,
                row: if i == j { idx(i)? } else { -1 },
                ..Default::default()
            });
        }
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
            ))?;
        }
        self.metric = Some(Metric {
            state: Vec::with_capacity(self.n),
            terms,
            history: Vec::new(),
            values: vec![Values::default(); self.n],
            audit: verify.then(|| Audit {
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

    pub fn assemble(
        &mut self,
        sys: &System,
        state: &[State],
        dt: f64,
        volume: f64,
    ) -> Result<(f64, f64), String> {
        let data = self.metric.as_mut().unwrap();
        data.calls += 1;
        data.state.clear();
        data.state
            .extend(state.iter().copied().map(DeviceState::from));
        assert_eq!(data.state.len(), self.n);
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
                data.state.as_ptr(),
                data.terms.as_ptr(),
                idx(data.terms.len())?,
                &mut out,
            ))?;
        }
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
    pub fn accepted(&mut self, props: &mut [Props]) -> Result<(), String> {
        if let Some(data) = &mut self.metric {
            assert_eq!(props.len(), self.n);
            unsafe {
                check(bo_metric_values(self.device.0, data.values.as_mut_ptr()))?;
            }
            for (p, v) in props.iter_mut().zip(&data.values) {
                for (m, value) in p.mass.iter_mut().zip(v.mass.0) {
                    m.0 = value;
                }
                p.rs.0 = v.rs;
                p.rv.0 = v.rv;
            }
        }
        Ok(())
    }
}

impl Metric {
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
