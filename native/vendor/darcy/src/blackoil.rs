//! Fully implicit CUDA black-oil backend. Rust owns the grid, controls, timestep
//! selection, convergence checks and accounting. The device owns the cell state.
use crate::{
    deck::{Deck, DeckWell},
    fluid::Fluid,
    gpu_fluid::{pack, State},
    model::Grid,
    well::connection_index,
    Options, Report, Stats,
};
use std::ffi::{c_void, CStr};

/// Preconditioner for the three-phase Newton system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Preconditioner {
    Auto,
    Dilu,
    CprAmg,
    CprAggregation,
}

/// Pressure solve diagnostics. A zero block width denotes graph aggregation.
#[derive(Clone, Copy, Debug)]
pub struct CprStats {
    pub band: usize,
    pub levels: usize,
    pub cycles: usize,
}

pub(crate) mod coupled;
pub(crate) mod linear;

type Triple = [f64; 3];
type Ptr = *mut c_void;

#[repr(C)]
struct Perf {
    i: i32,
    pad: i32,
    dz: f64,
}
#[repr(C)]
struct Control {
    begin: i32,
    end: i32,
    phase: i32,
    inject: i32,
    rate: f64,
    bhp: f64,
}
#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Well {
    bhp: f64,
    q: Triple,
}
#[repr(C)]
#[derive(Default)]
struct Summary {
    sum: Triple,
    scale: Triple,
    inventory: Triple,
    cnv: f64,
    weighted: f64,
    weight: f64,
    pressure: f64,
    linear: i32,
    bad: i32,
    cycles: i32,
}
#[repr(C)]
#[derive(Default)]
struct Mesh {
    n: i32,
    nnz: i32,
    colors: i32,
    wells: i32,
    perfs: i32,
    samples: i32,
    table_len: i32,
    row: *const i32,
    col: *const i32,
    diag: *const i32,
    rev: *const i32,
    color: *const i32,
    order: *const i32,
    offsets: *const i32,
    pv: *const f64,
    trans: *const f64,
    gravity: *const f64,
    state: *const State,
    perf: *const Perf,
    probe: *const i32,
    table: *const f64,
}
#[repr(C)]
struct HostLevel {
    n: i32,
    nnz: i32,
    row: *const i32,
    col: *const i32,
    parent: *const i32,
    edge: *const i32,
}
fn host_levels(symbolic: &[crate::gpu_aggregation::Level]) -> Result<Vec<HostLevel>, String> {
    symbolic
        .iter()
        .map(|g| {
            Ok(HostLevel {
                n: idx(g.row.len() - 1)?,
                nnz: idx(g.col.len())?,
                row: g.row.as_ptr(),
                col: g.col.as_ptr(),
                parent: g.parent.as_ptr(),
                edge: g.edge.as_ptr(),
            })
        })
        .collect::<Result<Vec<_>, String>>()
}
extern "C" {
    fn bo_create(
        mesh: *const Mesh,
        band: i32,
        graph: *const HostLevel,
        count: i32,
        handle: *mut Ptr,
    ) -> i32;
    fn bo_destroy(handle: Ptr);
    fn bo_error() -> *const std::ffi::c_char;
    fn bo_controls(handle: Ptr, controls: *const Control, wi: *const f64) -> i32;
    fn bo_begin(handle: Ptr, retry: bool) -> i32;
    fn bo_residual(
        handle: Ptr,
        dt: f64,
        increase: f64,
        startup: bool,
        summary: *mut Summary,
    ) -> i32;
    fn bo_correct(handle: Ptr, limit: i32, tol: f64, damping: f64, increase: f64) -> i32;
    fn bo_report(handle: Ptr, wells: *mut Well, samples: *mut [f64; 5]) -> i32;
}

fn check(status: i32) -> Result<(), String> {
    if status == 0 {
        Ok(())
    } else {
        Err(unsafe { CStr::from_ptr(bo_error()) }
            .to_string_lossy()
            .into_owned())
    }
}
struct Device(Ptr);
impl Drop for Device {
    fn drop(&mut self) {
        unsafe { bo_destroy(self.0) }
    }
}

fn idx(x: usize) -> Result<i32, String> {
    i32::try_from(x).map_err(|_| "CUDA index exceeds i32".into())
}

// Proper graph coloring includes the dense coupling between perforations of
// a rate-controlled well. Cells of a single color can be eliminated in parallel.
fn coloring(graph: &[Vec<usize>]) -> (Vec<i32>, Vec<i32>, Vec<i32>) {
    let mut color = vec![-1; graph.len()];
    let mut used = Vec::new();
    for (i, row) in graph.iter().enumerate() {
        used.clear();
        used.resize(row.len() + 1, false);
        for &j in row {
            if let Some(mark) = used.get_mut(color[j] as usize) {
                *mark = true;
            }
        }
        color[i] = used.iter().position(|x| !*x).unwrap() as i32;
    }
    let mut order = Vec::with_capacity(graph.len());
    let mut offsets = vec![0];
    for k in 0..=*color.iter().max().unwrap() {
        order.extend(
            (0..graph.len())
                .filter(|i| color[*i] == k)
                .map(|i| i as i32),
        );
        offsets.push(order.len() as i32);
    }
    (color, order, offsets)
}
impl Device {
    fn new(
        grid: &mut Grid,
        d: &Deck,
        blocks: &[usize],
        pc: Preconditioner,
        verbose: bool,
    ) -> Result<(Self, Option<CprStats>), String> {
        let n = idx(grid.pv.len())?;
        let mut row = vec![0];
        let mut col = vec![];
        let mut diag = vec![];
        for (i, edges) in grid.graph.iter_mut().enumerate() {
            edges.push(i);
            edges.sort_unstable();
            edges.dedup();
            diag.push(idx(col.len() + edges.binary_search(&i).unwrap())?);
            col.extend(edges.iter().map(|&j| j as i32));
            row.push(idx(col.len())?);
        }
        let edge = |i: usize, j: usize| row[i] as usize + grid.graph[i].binary_search(&j).unwrap();
        let mut rev = vec![0; col.len()];
        for (i, edges) in grid.graph.iter().enumerate() {
            for (k, &j) in edges.iter().enumerate() {
                rev[row[i] as usize + k] = edge(j, i) as i32;
            }
        }
        let mut trans = vec![0.; col.len()];
        let mut gravity = vec![0.; col.len()];
        for f in &grid.faces {
            let (a, b) = (edge(f.i, f.j), edge(f.j, f.i));
            trans[a] = f.trans;
            trans[b] = f.trans;
            gravity[a] = f.gravity;
            gravity[b] = -f.gravity;
        }
        let mut perf = vec![];
        for w in &d.wells {
            for &g in &w.cells {
                perf.push(Perf {
                    i: idx(grid.local[g])?,
                    pad: 0,
                    dz: d.tops[g] + 0.5 * d.dz[g] - w.depth,
                });
            }
        }
        let mut probe = vec![];
        for &g in blocks {
            if g == 0 || g > grid.local.len() || grid.local[g - 1] == usize::MAX {
                return Err(format!("invalid or inactive output block {g}"));
            }
            probe.push(idx(grid.local[g - 1])?);
        }
        let width = grid
            .graph
            .iter()
            .enumerate()
            .flat_map(|(i, es)| es.iter().map(move |j| i.abs_diff(*j)))
            .max()
            .unwrap_or(1)
            .max(1);
        let cpr = matches!(pc, Preconditioner::CprAmg | Preconditioner::CprAggregation)
            || (pc == Preconditioner::Auto && n > 512 && width <= 32);
        let band = if cpr && width <= 32 && pc != Preconditioner::CprAggregation {
            idx(width)?
        } else {
            0
        };
        let symbolic = if cpr && band == 0 {
            crate::gpu_aggregation::hierarchy(&row, &col, &trans)?
        } else {
            vec![]
        };
        let levels = host_levels(&symbolic)?;
        if cpr {
            // Keep the full well clique in the pressure stage and SpMV.
            // Color the physical graph only. In DILU we omit intra-color
            // well couplings to avoid serializing all layers of a long well.
            for (i, es) in grid.graph.iter_mut().enumerate() {
                let start = row[i] as usize;
                let mut e = start;
                es.retain(|_| {
                    let keep = trans[e] > 0.;
                    e += 1;
                    keep
                });
            }
        }
        let (color, order, offsets) = coloring(&grid.graph);
        let count = if band > 0 {
            ((n - 1) / band + 1).ilog2() as usize + 1
        } else {
            levels.len()
        };
        let info = cpr.then_some(CprStats {
            band: band as usize,
            levels: count,
            cycles: 0,
        });
        if verbose {
            let kind = if band > 0 {
                "cpr-amg-reduction"
            } else if cpr {
                "cpr-amg-aggregation"
            } else {
                "dilu"
            };
            eprintln!(
                "CUDA preconditioner {kind} band {band} levels {count} colors {}",
                offsets.len() - 1
            );
        }
        let table = pack(d);
        let state: Vec<State> = grid.state.iter().copied().map(Into::into).collect();
        let mesh = Mesh {
            n,
            nnz: idx(col.len())?,
            colors: idx(offsets.len() - 1)?,
            wells: idx(d.wells.len())?,
            perfs: idx(perf.len())?,
            samples: idx(probe.len())?,
            table_len: idx(table.len())?,
            row: row.as_ptr(),
            col: col.as_ptr(),
            diag: diag.as_ptr(),
            rev: rev.as_ptr(),
            color: color.as_ptr(),
            order: order.as_ptr(),
            offsets: offsets.as_ptr(),
            pv: grid.pv.as_ptr(),
            trans: trans.as_ptr(),
            gravity: gravity.as_ptr(),
            state: state.as_ptr(),
            perf: perf.as_ptr(),
            probe: probe.as_ptr(),
            table: table.as_ptr(),
        };
        let mut ptr = std::ptr::null_mut();
        // All slices are copied before this call returns. The handle remains
        // on the creating thread and its destructor releases every allocation.
        unsafe {
            check(bo_create(
                &mesh,
                band,
                levels.as_ptr(),
                idx(levels.len())?,
                &mut ptr,
            ))?;
        }
        Ok((Self(ptr), info))
    }

    fn controls(&self, d: &Deck, wells: &[DeckWell], pressure: f64) -> Result<(), String> {
        if wells.len() != d.wells.len() {
            return Err("CUDA requires a fixed completion layout".into());
        }
        let mut controls = vec![];
        let mut wi = vec![];
        for (w, base) in wells.iter().zip(&d.wells) {
            if w.name != base.name
                || w.cells != base.cells
                || w.depth != base.depth
                || w.injector != base.injector
            {
                return Err(format!(
                    "CUDA cannot change the layout or direction of {}",
                    w.name
                ));
            }
            if w.injector && !matches!(w.phase.as_str(), "WATER" | "GAS") {
                return Err("only water and gas injection supported".into());
            }
            let begin = idx(wi.len())?;
            for &g in &w.cells {
                let v = connection_index(d, w, g);
                if !v.is_finite() || v <= 0. {
                    return Err(format!("invalid well connection in {}", w.name));
                }
                wi.push(v);
            }
            let rate = if w.resv {
                let x = (pressure - d.pvtw[0]) * d.pvtw[2];
                w.rate * (1. + x * (1. + 0.5 * x)) / d.pvtw[1]
            } else {
                w.rate
            };
            controls.push(Control {
                begin,
                end: idx(wi.len())?,
                phase: match w.phase.as_str() {
                    "GAS" => 2,
                    "WATER" if w.injector => 1,
                    _ => 0,
                },
                inject: w.injector as i32,
                rate,
                bhp: w.bhp,
            });
        }
        unsafe { check(bo_controls(self.0, controls.as_ptr(), wi.as_ptr())) }
    }
}

fn max_abs(a: Triple) -> f64 {
    a.into_iter().map(f64::abs).fold(0., f64::max)
}

/// Run all schedule intervals. There is no fallback to CPU assembly or solves.
pub fn simulate(d: &Deck, opt: &Options, emit: impl FnMut(Report)) -> Result<Stats, String> {
    simulate_with(d, opt, Preconditioner::Auto, emit)
}

/// Select the device preconditioner explicitly.
pub fn simulate_with(
    d: &Deck,
    opt: &Options,
    pc: Preconditioner,
    mut emit: impl FnMut(Report),
) -> Result<Stats, String> {
    if !(opt.cnv > 0.
        && opt.cnv.is_finite()
        && opt.balance > 0.
        && opt.balance.is_finite()
        && opt.linear_tolerance > 0.
        && opt.linear_tolerance < 1.
        && opt.max_dt >= 1e-9)
    {
        return Err("invalid tolerance or step size".into());
    }
    let mut grid = Grid::new(d, &Fluid::new(d))?;
    let mut stats = Stats {
        active: grid.pv.len(),
        ..Stats::default()
    };
    let volume: f64 = grid.pv.iter().sum();
    let (gpu, info) = Device::new(&mut grid, d, &opt.blocks, pc, opt.verbose)?;
    stats.gpu_cpr = info;
    drop(grid);
    let mut wells = vec![Well::default(); d.wells.len()];
    let mut samples = vec![[0.; 5]; opt.blocks.len()];
    let mut out = Summary::default();
    let mut totals = [[0.; 3]; 2];
    let mut rates = totals;
    let mut initial = None;
    let mut day = 0.;
    let t = d.tuning.unwrap_or_default();
    let max_dt = opt.max_dt.min(t.max_dt);
    let mut dt = t.initial_dt.min(max_dt);
    let mut controls = d.wells.as_slice();
    let mut pressure = 0.;
    for (ix, &period) in d.tstep.iter().enumerate() {
        let changes = d.controls.get(&ix);
        if let Some(c) = changes {
            controls = c;
        }
        let resv = controls.iter().any(|w| w.resv);
        if ix == 0 || changes.is_some() {
            gpu.controls(d, controls, pressure)?;
        }
        let end = day + period;
        if !end.is_finite() || end - day <= 1e-9 {
            return Err(format!("invalid or too small report interval {}", ix + 1));
        }
        let mut retry = false;
        while end - day > 1e-9 {
            let left = end - day;
            let trial = if dt + 1e-9 < left && dt * 1.25 > left {
                left * 0.5
            } else {
                left.min(dt)
            };
            if day + trial <= day {
                return Err("timestep too small".into());
            }
            let increase = d.drsdt * trial;
            if resv && !retry && initial.is_some() {
                gpu.controls(d, controls, pressure)?;
            }
            unsafe { check(bo_begin(gpu.0, retry))? };
            let mut last = f64::INFINITY;
            let mut damping = 1_f64;
            let mut success = false;
            for iter in 0..=t.max_newton {
                unsafe {
                    check(bo_residual(
                        gpu.0,
                        trial,
                        increase,
                        initial.is_none() && !resv,
                        &mut out,
                    ))?;
                }
                if initial.is_none() {
                    initial = Some(out.inventory);
                    if resv {
                        pressure = out.mean(volume);
                        gpu.controls(d, controls, pressure)?;
                        unsafe {
                            check(bo_residual(gpu.0, trial, increase, true, &mut out))?;
                        }
                    }
                }
                stats.linear += out.linear as usize;
                if let Some(info) = stats.gpu_cpr.as_mut() {
                    info.cycles += out.cycles as usize;
                }
                if out.bad == 4 {
                    return Err(format!("invalid CPR pressure pivot at day {day}"));
                }
                if out.bad == 2 {
                    return Err("well coupling missing from Jacobian".into());
                }
                let mb = max_abs(std::array::from_fn(|i| out.sum[i] * out.scale[i])) * trial
                    / (volume * volume);
                if opt.verbose {
                    eprintln!("day {day:.5} dt {trial:.5} Newton {iter} linear {} cnv {:.3e} mb {mb:.3e} status {}",out.linear,out.cnv,out.bad);
                }
                if out.bad != 0 || !mb.is_finite() || !out.cnv.is_finite() {
                    break;
                }
                if iter >= t.min_newton && mb <= opt.balance && out.cnv <= opt.cnv {
                    unsafe {
                        check(bo_report(gpu.0, wells.as_mut_ptr(), samples.as_mut_ptr()))?;
                    }
                    rates = [[0.; 3]; 2];
                    for (w, q) in controls.iter().zip(&wells) {
                        for i in 0..3 {
                            let k = w.injector as usize;
                            rates[k][i] += q.q[i];
                            totals[k][i] += q.q[i] * trial;
                        }
                    }
                    pressure = out.mean(volume);
                    stats.max_cnv = stats.max_cnv.max(out.cnv);
                    stats.max_balance = stats.max_balance.max(mb);
                    stats.accepted += 1;
                    day += trial;
                    let grow = match iter {
                        0..=4 => 3.,
                        5..=7 => 2.,
                        8..=9 => 1.3,
                        10 => 1.,
                        _ => 0.6,
                    };
                    dt = (trial * grow).max(t.min_dt).min(max_dt);
                    retry = false;
                    success = true;
                    break;
                }
                if iter == t.max_newton {
                    break;
                }
                if iter > 2 && out.cnv > last * 1.1 {
                    damping = (damping * 0.75).max(0.4);
                } else if out.cnv < last * 0.5 {
                    // Resume full steps once the local defect has halved.
                    damping = 1.;
                }
                last = out.cnv;
                stats.newton += 1;
                unsafe {
                    check(bo_correct(
                        gpu.0,
                        idx(t.max_linear)?,
                        opt.linear_tolerance,
                        damping,
                        increase,
                    ))?;
                }
            }
            if !success {
                retry = true;
                stats.rejected += 1;
                dt = trial * 0.35;
                if dt < t.min_dt.min(max_dt) {
                    return Err(format!(
                        "failed to converge on day {day} (report {})",
                        ix + 1
                    ));
                }
            }
        }
        day = end;
        emit(Report {
            day,
            pressure,
            production: rates[0],
            injection: rates[1],
            produced: totals[0],
            injected: totals[1],
            bhp: controls
                .iter()
                .zip(&wells)
                .map(|(w, v)| (w.name.clone(), v.bhp))
                .collect(),
            blocks: opt
                .blocks
                .iter()
                .zip(&samples)
                .map(|(&g, &[p, sw, sg, rs, rv])| (g, p, sw, sg, rs, rv))
                .collect(),
        });
    }
    let first = initial.ok_or("empty simulation")?;
    stats.inventory_error = std::array::from_fn(|i| {
        (out.inventory[i] - first[i] + totals[0][i] - totals[1][i])
            / (first[i] + totals[1][i]).max(totals[0][i]).max(1.)
    });
    Ok(stats)
}

impl Summary {
    fn mean(&self, volume: f64) -> f64 {
        if self.weight > 0. {
            self.weighted / self.weight
        } else {
            self.pressure / volume
        }
    }
}
