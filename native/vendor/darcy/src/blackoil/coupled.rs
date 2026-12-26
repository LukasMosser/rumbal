//! Exact, externally controlled intervals on the existing CUDA solver.
use super::{
    bo_begin, bo_correct, bo_report, bo_residual, check, connection_index, idx, max_abs, CprStats,
    Deck, DeckWell, Device, Fluid, Grid, Options, Preconditioner, Ptr, Report, Stats, Summary,
    Triple, Well,
};
use crate::coupling::{Step, WellFlow};

#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Perforation {
    head: f64,
    q: Triple,
}

extern "C" {
    fn bo_enable_producer_crossflow(solver: Ptr);
    fn bo_snapshot(solver: Ptr, cells: *mut Ptr) -> i32;
    fn bo_release_snapshot(cells: Ptr);
    fn bo_restore(solver: Ptr, cells: Ptr) -> i32;
    fn bo_perforations(solver: Ptr, output: *mut Perforation) -> i32;
}

pub(crate) struct Checkpoint(Ptr);
impl Drop for Checkpoint {
    fn drop(&mut self) {
        unsafe { bo_release_snapshot(self.0) }
    }
}

pub(crate) struct Engine {
    device: Device,
    volume: f64,
    active: usize,
    cpr: Option<CprStats>,
    wells: Vec<Well>,
    perfs: Vec<Perforation>,
    blocks: Vec<[f64; 5]>,
}

fn report(day: f64, pressure: f64, blocks: Vec<crate::model::BlockSample>) -> Report {
    Report {
        day,
        pressure,
        blocks,
        production: [0.; 3],
        injection: [0.; 3],
        produced: [0.; 3],
        injected: [0.; 3],
        bhp: vec![],
    }
}

impl Engine {
    pub(crate) fn enable_producer_crossflow(&self) {
        unsafe { bo_enable_producer_crossflow(self.device.0) }
    }

    pub(crate) fn new(
        d: &Deck,
        opt: &Options,
        pc: Preconditioner,
    ) -> Result<(Self, Checkpoint, Step), String> {
        // Use the same host initialization that supplies the CUDA grid. No
        // CPU linear system or residual assembly is built for this session.
        let fluid = Fluid::new(d);
        let mut grid = Grid::new(d, &fluid)?;
        let mut start = Summary::default();
        let volume = grid.pv.iter().sum();
        for (&s, &pv) in grid.state.iter().zip(&grid.pv) {
            let props = fluid.eval(s, f64::INFINITY);
            for (amount, m) in start.inventory.iter_mut().zip(props.mass) {
                *amount += pv * m.0;
            }
            start.weighted += pv * s.p * (1. - s.sw);
            start.weight += pv * (1. - s.sw);
            start.pressure += pv * s.p;
        }
        let samples = opt
            .blocks
            .iter()
            .map(|&g| {
                let s = grid.state[grid.local[g - 1]];
                let props = fluid.eval(s, f64::INFINITY);
                (g, s.p, s.sw, s.sg(), props.rs.0, props.rv.0)
            })
            .collect();
        let (device, cpr) = Device::new(&mut grid, d, &opt.blocks, pc, opt.verbose)?;
        device.controls(d, &d.wells, start.mean(volume))?;
        let engine = Self {
            device,
            cpr,
            volume,
            active: grid.pv.len(),
            wells: vec![Well::default(); d.wells.len()],
            perfs: vec![Perforation::default(); d.wells.iter().map(|w| w.cells.len()).sum()],
            blocks: vec![[0.; 5]; opt.blocks.len()],
        };
        let step = Step::start(
            report(0., start.mean(volume), samples),
            start.inventory,
            engine.stats(),
        );
        let initial = engine.snapshot()?;
        Ok((engine, initial, step))
    }

    fn stats(&self) -> Stats {
        Stats {
            active: self.active,
            gpu_cpr: self.cpr,
            ..Stats::default()
        }
    }

    fn snapshot(&self) -> Result<Checkpoint, String> {
        let mut p = std::ptr::null_mut();
        unsafe {
            // Freeze next-step hydrostatics from this trial's own solution.
            check(bo_begin(self.device.0, false))?;
            check(bo_snapshot(self.device.0, &mut p))?;
        }
        Ok(Checkpoint(p))
    }

    pub(crate) fn evaluate(
        &mut self,
        d: &Deck,
        opt: &Options,
        old: &Checkpoint,
        controls: &[DeckWell],
        day: f64,
        dt: f64,
    ) -> Result<(Checkpoint, Step), String> {
        // Layout and injected phase are constant for a session. All new
        // rates are standard volumes, so no RESV pressure conversion occurs.
        self.device.controls(d, controls, 0.)?;
        let gpu = self.device.0;
        unsafe { check(bo_restore(gpu, old.0))? };
        let t = d.tuning.unwrap_or_default();
        let mut stats = self.stats();
        let mut out = Summary::default();
        let mut last = f64::INFINITY;
        let mut damping = 1_f64;
        let increase = d.drsdt * dt;
        for iter in 0..=t.max_newton {
            unsafe {
                check(bo_residual(
                    gpu,
                    dt,
                    increase,
                    day == 0. && iter == 0,
                    &mut out,
                ))?
            };
            stats.linear += out.linear as usize;
            if let Some(info) = &mut stats.gpu_cpr {
                info.cycles += out.cycles as usize;
            }
            let mb = max_abs(std::array::from_fn(|i| out.sum[i] * out.scale[i])) * dt
                / (self.volume * self.volume);
            if opt.verbose {
                eprintln!(
                    "CUDA trial day {day} dt {dt} Newton {iter} cnv {:.3e} mb {mb:.3e}",
                    out.cnv
                );
            }
            if out.bad != 0 || !mb.is_finite() || !out.cnv.is_finite() {
                return Err(format!(
                    "invalid CUDA coupling residual at day {day}, status {}",
                    out.bad
                ));
            }
            if iter >= t.min_newton && mb <= opt.balance && out.cnv <= opt.cnv {
                unsafe {
                    check(bo_report(
                        gpu,
                        self.wells.as_mut_ptr(),
                        self.blocks.as_mut_ptr(),
                    ))?;
                    check(bo_perforations(gpu, self.perfs.as_mut_ptr()))?;
                }
                stats.max_cnv = out.cnv;
                stats.max_balance = mb;
                stats.accepted = 1;
                let blocks = opt
                    .blocks
                    .iter()
                    .zip(&self.blocks)
                    .map(|(&g, &[p, sw, sg, rs, rv])| (g, p, sw, sg, rs, rv))
                    .collect();
                let mut step = Step::start(
                    report(day + dt, out.mean(self.volume), blocks),
                    out.inventory,
                    stats,
                );
                let mut perfs = self.perfs.iter();
                for (w, result) in controls.iter().zip(&self.wells) {
                    let values = w
                        .cells
                        .iter()
                        .zip(perfs.by_ref())
                        .map(|(&g, p)| (p.head, connection_index(d, w, g), p.q));
                    step.wells
                        .push(WellFlow::new(w, result.bhp, result.q, dt, values));
                }
                return Ok((self.snapshot()?, step));
            }
            if iter == t.max_newton {
                break;
            }
            if iter > 2 && out.cnv > last * 1.1 {
                damping = (damping * 0.75).max(0.4);
            } else if out.cnv < last * 0.5 {
                damping = 1.;
            }
            last = out.cnv;
            stats.newton += 1;
            unsafe {
                check(bo_correct(
                    gpu,
                    idx(t.max_linear)?,
                    opt.linear_tolerance,
                    damping,
                    increase,
                ))?
            };
        }
        Err(format!(
            "CUDA coupling step did not converge at day {day} for dt {dt}"
        ))
    }
}
