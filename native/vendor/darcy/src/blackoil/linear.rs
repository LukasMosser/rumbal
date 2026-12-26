//! GPU 3 × 3 black-oil systems with host or device assembly.
mod metric;
use super::{bo_create, check, coloring, host_levels, idx, CprStats, Device, Mesh, Ptr, Summary};
use crate::{
    gpu_aggregation::hierarchy,
    linear::{Block, System, V},
    model::Face,
};

extern "C" {
    fn bo_solve(
        handle: Ptr,
        matrix: *const Block,
        rhs: *const V,
        x: *mut V,
        limit: i32,
        tolerance: f64,
        summary: *mut Summary,
    ) -> i32;
}

pub(crate) struct Solver {
    device: Device,
    n: usize,
    nnz: usize,
    pub stats: CprStats,
    pub metric: Option<metric::Metric>,
}

impl Solver {
    pub fn new(system: &System, faces: &[Face]) -> Result<Self, String> {
        let n = system.rhs.len();
        let nnz = system.a.len();
        let indices = |v: &[usize]| {
            v.iter()
                .copied()
                .map(idx)
                .collect::<Result<Vec<_>, String>>()
        };
        let row = indices(&system.row)?;
        let col = indices(&system.col)?;
        let diag = indices(&system.diag)?;
        let mut rev = Vec::with_capacity(nnz);
        for i in 0..n {
            for &j in &system.col[system.row[i]..system.row[i + 1]] {
                rev.push(idx(system.index(j, i))?);
            }
        }
        // As on the device-assembled path, keep full well coupling in the
        // pressure operator but color just the physical edges for DILU.
        let mut trans = vec![0.; nnz];
        let mut graph = vec![Vec::new(); n];
        for f in faces {
            graph[f.i].push(f.j);
            graph[f.j].push(f.i);
            trans[f.ij] += f.trans;
            trans[f.ji] += f.trans;
        }
        let (color, order, offsets) = coloring(&graph);
        let symbolic = hierarchy(&row, &col, &trans)?;
        let levels = host_levels(&symbolic)?;
        let mesh = Mesh {
            n: idx(n)?,
            nnz: idx(nnz)?,
            colors: idx(offsets.len() - 1)?,
            row: row.as_ptr(),
            col: col.as_ptr(),
            diag: diag.as_ptr(),
            rev: rev.as_ptr(),
            color: color.as_ptr(),
            order: order.as_ptr(),
            offsets: offsets.as_ptr(),
            ..Mesh::default()
        };
        let mut ptr = std::ptr::null_mut();
        // All graph data is copied synchronously before the slices expire.
        unsafe {
            check(bo_create(
                &mesh,
                0,
                levels.as_ptr(),
                idx(levels.len())?,
                &mut ptr,
            ))?;
        }
        Ok(Self {
            device: Device(ptr),
            n,
            nnz,
            metric: None,
            stats: CprStats {
                band: 0,
                levels: levels.len(),
                cycles: 0,
            },
        })
    }
    pub fn solve(&mut self, system: &mut System, tol: f64, limit: usize) -> Result<bool, String> {
        assert_eq!(self.n, system.rhs.len());
        assert_eq!(self.n, system.x.len());
        assert_eq!(self.nnz, system.a.len());
        let mut summary = Summary::default();
        // Block and V are transparent wrappers around fixed-size f64 arrays.
        // The call synchronizes before the returned solution is read.
        unsafe {
            check(bo_solve(
                self.device.0,
                if self.metric.is_some() {
                    std::ptr::null()
                } else {
                    system.a.as_ptr()
                },
                system.rhs.as_ptr(),
                system.x.as_mut_ptr(),
                idx(limit)?,
                tol,
                &mut summary,
            ))?;
        }
        self.stats.cycles += summary.cycles as usize;
        system.iterations = summary.linear as usize;
        match summary.bad {
            0 => Ok(true),
            3 => Ok(false),
            code => Err(format!("CUDA CPR-AMG setup failed (code {code})")),
        }
    }
}
