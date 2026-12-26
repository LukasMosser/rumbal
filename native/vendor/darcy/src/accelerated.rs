//! Device-resident, two-phase fully implicit solver for layered Cartesian grids.
//! One pressure node is added for the injector to keep its coupling sparse.
use crate::{
    deck::Deck,
    fluid::{c, Fluid, DARCY, FT3_PER_BBL},
};
use std::{
    ffi::{c_void, CStr},
    time::Instant,
};

// CUDA kernels use 32-bit CSR indexing. A row never contains its diagonal.
struct Graph {
    row: Vec<i32>,
    col: Vec<i32>,
    weight: Vec<f64>,
}
impl Graph {
    fn new(n: usize) -> Self {
        let mut row = Vec::with_capacity(n + 1);
        row.push(0);
        Self {
            row,
            col: Vec::with_capacity(n * 6),
            weight: Vec::with_capacity(n * 6),
        }
    }
    fn edge(&mut self, j: usize, w: f64) {
        self.col.push(j as i32);
        self.weight.push(w);
    }
    fn end(&mut self) {
        self.row.push(self.col.len() as i32);
    }
    fn range(&self, i: usize) -> std::ops::Range<usize> {
        self.row[i] as usize..self.row[i + 1] as usize
    }
    fn n(&self) -> usize {
        self.row.len() - 1
    }

    // Pair strong connections first. Score relative to the largest incident
    // weight on both ends, so a conductive streak cannot absorb an entire layer.
    fn pair(&self) -> (Vec<i32>, usize) {
        let n = self.n();
        let mut group = vec![-1; n];
        let mut sizes = Vec::with_capacity(n);
        let strength: Vec<_> = (0..n)
            .map(|i| self.range(i).map(|k| self.weight[k]).fold(1e-30, f64::max))
            .collect();
        for i in 0..n {
            if group[i] >= 0 {
                continue;
            }
            let mut score = 0.;
            let mut best = i;
            for k in self.range(i) {
                let j = self.col[k] as usize;
                let s = self.weight[k] / strength[i].max(strength[j]);
                if group[j] < 0 && s > score {
                    best = j;
                    score = s;
                }
            }
            if best != i {
                group[i] = sizes.len() as i32;
                group[best] = group[i];
                sizes.push(2);
            }
        }
        for i in 0..n {
            if group[i] >= 0 {
                continue;
            }
            let mut score = 0.;
            for k in self.range(i) {
                let j = self.col[k] as usize;
                let g = group[j];
                let s = self.weight[k] / strength[i].max(strength[j]);
                if g >= 0 && sizes[g as usize] < 3 && s > score {
                    group[i] = g;
                    score = s;
                }
            }
            if group[i] < 0 {
                group[i] = sizes.len() as i32;
                sizes.push(0);
            }
            sizes[group[i] as usize] += 1;
        }
        (group, sizes.len())
    }
    fn merge(&self, parent: &[i32], n: usize) -> (Self, Vec<i32>) {
        let mut first = vec![-1; n];
        let mut next = vec![-1; self.n()];
        for (i, &p) in parent.iter().enumerate() {
            next[i] = std::mem::replace(&mut first[p as usize], i as i32);
        }
        let mut coarse = Self::new(n);
        let mut index = vec![-1; n];
        let mut map = vec![-1; self.col.len()];
        for (p, mut i) in first.into_iter().enumerate() {
            let begin = coarse.col.len() as i32;
            while i >= 0 {
                for e in self.range(i as usize) {
                    let q = parent[self.col[e] as usize] as usize;
                    if p == q {
                        continue;
                    }
                    if index[q] < begin {
                        index[q] = coarse.col.len() as i32;
                        coarse.edge(q, 0.);
                    }
                    coarse.weight[index[q] as usize] += self.weight[e];
                    map[e] = index[q];
                }
                i = next[i as usize];
            }
            coarse.end();
        }
        (coarse, map)
    }
    fn coarsen(&self) -> (Self, Vec<i32>, Vec<i32>) {
        let (mut p, m) = self.pair();
        let (middle, _) = self.merge(&p, m);
        let (q, n) = middle.pair();
        for i in &mut p {
            *i = q[*i as usize];
        }
        let (next, map) = self.merge(&p, n);
        (next, p, map)
    }
}

#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Cell {
    pv: f64,
    depth: f64,
    wi: f64,
    datum: f64,
    bhp: f64,
    well: i32,
    pad: i32,
}
#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Output {
    cnv: f64,
    bad_pv: f64,
    oil_res: f64,
    water_res: f64,
    pressure: f64,
    weight: f64,
    oil: f64,
    water: f64,
    bhp: f64,
    injection: f64,
    opr: [f64; 8],
    wpr: [f64; 8],
}
type Ptr = *mut c_void;
extern "C" {
    fn gpu_create(
        n: i32,
        cells: *const Cell,
        initial: *const [f64; 2],
        fluid: *const f64,
        ptr: *mut Ptr,
    ) -> i32;
    fn gpu_level(
        ptr: Ptr,
        n: i32,
        row: *const i32,
        col: *const i32,
        w: *const f64,
        parent: *const i32,
        map: *const i32,
    ) -> i32;
    fn gpu_assemble(ptr: Ptr, dt: f64, target: f64, o: *mut Output) -> i32;
    fn gpu_solve(ptr: Ptr, steps: i32, damping: f64, rel: *mut f64) -> i32;
    fn gpu_history(ptr: Ptr, accept: bool, ratio: f64) -> i32;
    fn gpu_free(ptr: Ptr);
    fn gpu_error() -> *const std::ffi::c_char;
}
fn check(code: i32) -> Result<(), String> {
    if code == 0 {
        Ok(())
    } else {
        Err(unsafe { CStr::from_ptr(gpu_error()) }
            .to_string_lossy()
            .into_owned())
    }
}
struct Device(Ptr);
impl Drop for Device {
    fn drop(&mut self) {
        unsafe { gpu_free(self.0) }
    }
}

fn validate(d: &Deck) -> Result<usize, String> {
    let bad = |msg: &str| Err(format!("unsupported CUDA deck: {msg}"));
    if !d.pvto.is_empty()
        || !d.pvtg.is_empty()
        || d.pvtw.len() != 5
        || d.pvdo.len() < 2
        || d.pvdo.len() > 64
        || d.swof.len() < 2
        || d.swof.len() > 64
        || d.swof.iter().any(|r| r[3] != 0.)
        || d.sgof
            .first()
            .is_none_or(|r| r[0] != 0. || r[1] != 0. || r[2] != d.swof[0][2])
        || d.sgas.iter().any(|s| *s != 0.)
        || (!d.equil.is_empty() && (d.equil[4] > d.tops[0] || d.equil[5] != 0.))
    {
        return bad("requires PVDO, zero capillary pressure and no initial gas");
    }
    if d.wells.len() > 8
        || !d.controls.is_empty()
        || d.wells.iter().filter(|w| w.injector).count() != 1
        || d.wells.iter().any(|w| {
            if w.injector {
                w.phase != "WATER" || !w.resv || w.rate <= 0. || !w.rate.is_finite()
            } else {
                w.phase != "OIL" || w.rate.is_finite()
            }
        })
    {
        return bad(
            "requires fixed BHP oil producers and one water RESV injector, at most 8 wells",
        );
    }
    if [&d.dx, &d.dy, &d.dz]
        .iter()
        .any(|a| a.iter().any(|x| *x != a[0]))
        || d.tops
            .iter()
            .enumerate()
            .any(|(i, z)| (*z - d.tops[0] - (i / (d.nx * d.ny)) as f64 * d.dz[0]).abs() > 1e-6)
    {
        return bad("requires a uniform Cartesian grid with flat layers");
    }
    Ok(d.wells.iter().position(|w| w.injector).unwrap())
}
fn device(d: &Deck, f: &Fluid, injector: usize) -> Result<(Device, f64), String> {
    let (mut cells, mut initial) = (vec![], vec![]);
    let mut local = vec![usize::MAX; d.actnum.len()];
    let mut volume = 0.;
    let (dx, dy, dz) = (d.dx[0], d.dy[0], d.dz[0]);
    let plane = d.nx * d.ny;
    for (g, i) in local.iter_mut().enumerate() {
        if d.actnum[g] == 0. {
            continue;
        }
        *i = cells.len();
        let depth = d.tops[g] + dz * 0.5;
        let pv = d.poro[g] * dx * dy * dz / FT3_PER_BBL;
        let s = f.initial(d, g, depth);
        cells.push(Cell {
            pv,
            depth,
            well: -1,
            ..Cell::default()
        });
        initial.push([s.p, s.sw]);
        volume += pv;
    }
    let n = cells.len();
    for (k, w) in d.wells.iter().enumerate() {
        for &g in &w.cells {
            let cell = &mut cells[local[g]];
            if cell.well >= 0 {
                return Err("CUDA requires distinct perforations".into());
            }
            cell.well = k as i32;
            cell.wi = crate::well::connection_index(d, w, g);
            if !cell.wi.is_finite() || cell.wi <= 0. {
                return Err("invalid connection index".into());
            }
            cell.datum = w.depth;
            cell.bhp = if w.injector { 0. } else { w.bhp };
        }
    }
    let inj = &d.wells[injector];
    initial.push([initial[local[inj.cells[0]]][0], 0.]);
    cells.push(Cell {
        bhp: inj.bhp,
        well: injector as i32,
        ..Cell::default()
    });
    let mut data = vec![d.density[0], d.density[1], d.rock[0], d.rock[1]];
    data.extend(&d.pvtw);
    data.extend([d.pvdo.len() as f64, d.swof.len() as f64]);
    for r in &d.pvdo {
        data.extend([r[0], 1. / r[1], 1. / (r[1] * r[2])]);
    }
    for r in &d.swof {
        data.extend(&r[..3]);
    }
    data.resize(395, 0.);
    let mut graph = Graph::new(n + 1);
    for (g, &i) in local.iter().enumerate() {
        if i == usize::MAX {
            continue;
        }
        for (stride, pos, count, perm, delta) in [
            (1, g % d.nx, d.nx, &d.permx, dx),
            (d.nx, g % plane / d.nx, d.ny, &d.permy, dy),
            (plane, g / plane, d.nz, &d.permz, dz),
        ] {
            for h in [
                pos.checked_sub(1).map(|_| g - stride),
                (pos + 1 < count).then_some(g + stride),
            ]
            .into_iter()
            .flatten()
            {
                if local[h] != usize::MAX {
                    let t =
                        2. * DARCY * dx * dy * dz / (delta * delta * (1. / perm[g] + 1. / perm[h]));
                    graph.edge(local[h], t);
                }
            }
        }
        if cells[i].well == injector as i32 {
            graph.edge(n, cells[i].wi);
        }
        graph.end();
    }
    for &g in &inj.cells {
        let i = local[g];
        graph.edge(i, cells[i].wi);
    }
    graph.end();
    // Upload copies every slice before returning. The owning handle never
    // escapes this thread and is released on all early returns.
    let mut ptr = std::ptr::null_mut();
    unsafe {
        check(gpu_create(
            (n + 1) as i32,
            cells.as_ptr(),
            initial.as_ptr(),
            data.as_ptr(),
            &mut ptr,
        ))?;
    }
    let handle = Device(ptr);
    eprint!("active={n} volume={volume:.3} AMG:");
    loop {
        let (next, p, map) = graph.coarsen();
        let last = graph.n() <= 128 || next.n() >= graph.n();
        eprint!(" {}", graph.n());
        unsafe {
            check(gpu_level(
                ptr,
                graph.n() as i32,
                graph.row.as_ptr(),
                graph.col.as_ptr(),
                graph.weight.as_ptr(),
                if last { std::ptr::null() } else { p.as_ptr() },
                map.as_ptr(),
            ))?;
        }
        if last {
            break;
        }
        graph = next;
    }
    eprintln!();
    Ok((handle, volume))
}
pub fn run(d: &Deck, until: f64, verbose: bool, start: Instant) -> Result<(), String> {
    // The CUDA constant-memory table belongs to the device context.
    static DEVICE: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = DEVICE.lock().map_err(|_| "previous CUDA run panicked")?;
    if until.is_nan() || until <= 0. {
        return Err("expected a positive end day".into());
    }
    let injector = validate(d)?;
    let f = Fluid::new(d);
    let (gpu, volume) = device(d, &f, injector)?;
    let ptr = gpu.0;
    let initial_cells = d.actnum.iter().filter(|x| **x > 0.).count();
    let w = &d.wells[injector];
    let t = d.tuning.unwrap_or_default();
    let mut dt = t.initial_dt;
    let mut last_dt = 0.;
    let mut retry = false;
    let mut wells = String::new();
    for var in ["WOPR", "WWPR"] {
        for well in &d.wells {
            if !well.injector {
                wells.push_str(&format!(",{var}_{}", well.name));
            }
        }
    }
    let (mut day, mut end) = (0., 0.);
    let mut out = Output::default();
    let mut totals = [0.; 3];
    let (mut steps, mut cuts, mut newton, mut linear) = (0, 0, 0, 0);
    let mut worst = [0_f64; 3];
    unsafe {
        check(gpu_assemble(ptr, dt, w.rate, &mut out))?;
    }
    if [out.weight, out.oil, out.water]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0.)
    {
        return Err("CUDA requires positive oil and water inventories".into());
    }
    let mut p = out.pressure / out.weight;
    let initial = [out.oil, out.water];
    println!("day,FOPR,FWPR,FWIR,FOPT,FWPT,FWIT,FPR,{},steps,cuts,newton,linear,mb,cnv,bad_pv_fraction,oil_error,water_error,elapsed_s{wells}",d.wells.iter().map(|w|format!("WBHP_{}",w.name)).collect::<Vec<_>>().join(","));
    for &period in &d.tstep {
        end = (end + period).min(until);
        while day + 1e-9 < end {
            let left = end - day;
            dt = dt.min(t.max_dt).min(left);
            if dt + 1e-9 < left && 1.3 * dt > left {
                dt = 0.5 * left;
            }
            // Extrapolate only after the initial injection transient. Always
            // retry from the last converged state after a failed Newton step.
            let ratio = if !retry && steps >= 3 && last_dt > 0. {
                (dt / last_dt).min(1.25)
            } else {
                0.
            };
            unsafe {
                check(gpu_history(ptr, false, ratio))?;
            }
            let target = w.rate * f.water_pvt(c(p))[0].0;
            let mut accepted = false;
            let mut previous = f64::INFINITY;
            let mut damping = 1.;
            for it in 0..=t.max_newton {
                unsafe {
                    check(gpu_assemble(ptr, dt, target, &mut out))?;
                }
                let mb = out.oil_res.abs().max(out.water_res.abs()) * dt / volume;
                let bad = out.bad_pv / volume;
                let ok = out.cnv <= 1e-3 || (bad < 1e-4 && out.cnv < 0.01);
                let control = (out.injection - target).abs() < 0.01
                    || ((out.bhp - w.bhp).abs() < 1e-5 && out.injection <= target);
                if verbose {
                    eprint!("day={day:.5} dt={dt:.5} it={it} mb={mb:.2e} cnv={:.2e} bad={bad:.2e} bhp={:.2} inj={:.3}",out.cnv,out.bhp,out.injection);
                }
                if !mb.is_finite()
                    || !out.cnv.is_finite()
                    || !out.pressure.is_finite()
                    || !out.weight.is_finite()
                    || out.weight <= 0.
                {
                    break;
                }
                if it >= t.min_newton.max(1) && ok && mb <= 5e-9 && control {
                    if verbose {
                        eprintln!(" accepted");
                    }
                    unsafe {
                        check(gpu_history(ptr, true, 0.))?;
                    }
                    for (m, v) in worst.iter_mut().zip([mb, out.cnv, bad]) {
                        *m = m.max(v);
                    }
                    last_dt = dt;
                    retry = false;
                    day += dt;
                    steps += 1;
                    p = out.pressure / out.weight;
                    totals[0] += out.opr.iter().sum::<f64>() * dt;
                    totals[1] += out.wpr.iter().sum::<f64>() * dt;
                    totals[2] += out.injection * dt;
                    dt *= if it <= 7 {
                        1.8
                    } else if it <= 13 {
                        1.3
                    } else if it >= 18 {
                        0.8
                    } else {
                        1.
                    };
                    accepted = true;
                    break;
                }
                if it == t.max_newton {
                    break;
                }
                let mut rel = 0.;
                // Spend less work on the first two inexact Newton corrections.
                let k = if it < 2 { 6 } else { 14 }
                    .min(t.max_linear)
                    .min(2 * initial_cells + 1);
                if out.cnv > previous * 1.1 && it >= 3 {
                    damping = 0.75;
                } else if out.cnv < previous * 0.65 {
                    damping = 1.;
                }
                previous = out.cnv;
                unsafe {
                    check(gpu_solve(ptr, k as i32, damping, &mut rel))?;
                }
                newton += 1;
                linear += k;
                if verbose {
                    eprintln!(" rel={rel:.3e}");
                }
                if !rel.is_finite() {
                    break;
                }
            }
            if !accepted {
                eprintln!(
                    "cut dt={dt:.6} day={day:.6} cnv={:.2e} inj={:.3}",
                    out.cnv, out.injection
                );
                retry = true;
                cuts += 1;
                dt *= 0.4;
                if dt < t.min_dt.max(1e-6) {
                    return Err(format!("timestep failed at day {day}"));
                }
            }
        }
        let oil_err = (out.oil - initial[0] + totals[0]) / initial[0];
        let water_err = (out.water - initial[1] + totals[1] - totals[2]) / initial[1];
        let bhps = d
            .wells
            .iter()
            .map(|w| if w.injector { out.bhp } else { w.bhp }.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let mut rates = String::new();
        for r in [out.opr, out.wpr] {
            for (j, well) in d.wells.iter().enumerate() {
                if !well.injector {
                    rates.push_str(&format!(",{}", r[j]));
                }
            }
        }
        println!("{day},{},{},{},{},{},{},{p},{bhps},{steps},{cuts},{newton},{linear},{},{},{},{oil_err},{water_err},{:.6}{rates}",out.opr.iter().sum::<f64>(),out.wpr.iter().sum::<f64>(),out.injection,totals[0],totals[1],totals[2],worst[0],worst[1],worst[2],start.elapsed().as_secs_f64());
        if day + 1e-9 >= until {
            break;
        }
    }
    Ok(())
}

/// Choose the compact two-equation specialization only where gas stays absent.
pub fn supports(d: &Deck) -> bool {
    validate(d).is_ok()
}
