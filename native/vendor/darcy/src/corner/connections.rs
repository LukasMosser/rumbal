//! Corner-point two-point flux approximation in metric deck units.
//! Lateral faces are clipped on their shared pillars. Vertical contacts
//! follow the GAP / TOPBOT / TOP pinch convention. Output is one positive
//! coefficient per pair, suitable for adding equal and opposite fluxes.
use super::{Cell, Grid, Input};
use std::collections::HashMap;

/// One undirected edge of the positive-transmissibility graph.
/// At a fault, the global cell index on the plus side may be smaller.
#[derive(Debug, Clone, Copy)]
pub struct Connection {
    /// Global cell whose positive face is used, zero-based.
    pub a: usize,
    /// Global cell whose negative face is used, zero-based.
    pub b: usize,
    /// Logical X, Y or Z axis (0, 1 or 2), also for non-neighbor edges.
    pub axis: usize,
    /// m³ cP/(bar day).
    pub trans: f64,
}

type Point = [f64; 3];
// Corners on the two pillars of a lateral face or two sides of a Z face.
// The first two vertices are the shallow edge, followed by the deep edge
// in the same pillar order.
type Face = [Point; 4];

// mD * m * bar / cP -> m³/day, from 1 Darcy = 1e-7 / 101325 m².
const METRIC: f64 = 864.0 / 101325.0;

fn diff(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn quad_normal(face: &Face) -> Point {
    cross(diff(face[3], face[0]), diff(face[2], face[1])).map(|n| n * 0.5)
}

// At an intersection the two edges have equal depth at a common
// fractional distance between pillars. First move along each sloping
// pillar to that depth, then interpolate across the resulting span.
fn crossing(a: &[Point], b: &[Point]) -> Point {
    let dz0 = a[0][2] - b[0][2];
    let dz1 = a[1][2] - b[1][2];
    let t = dz0 / (dz0 - dz1);
    let z = a[0][2] * (1. - t) + a[1][2] * t;
    let pillar = |p: usize, dz: f64, c: usize| a[p][c] + (b[p][c] - a[p][c]) * ((a[p][2] - z) / dz);
    let coord = |c| pillar(0, dz0, c) * (1. - t) + pillar(1, dz1, c) * t;
    [coord(0), coord(1), z]
}

fn crosses(a: &[Point], b: &[Point]) -> bool {
    (a[0][2] - b[0][2]) * (a[1][2] - b[1][2]) < 0.
}

// The common face is the intersection of two strips in (pillar
// fraction, depth). Traverse the deeper top edge, then return along
// the shallower bottom. The footprint has at most six vertices.
fn contact(a: &Face, b: &Face) -> Point {
    if [a, b]
        .iter()
        .any(|p| p[0][2] == p[2][2] && p[1][2] == p[3][2])
    {
        return [0.; 3];
    }
    if (0..4).all(|i| a[i][2] == b[i][2]) {
        return quad_normal(a);
    }
    let deeper = |a: Point, b: Point| if a[2] > b[2] { a } else { b };
    let shallower = |a: Point, b: Point| if a[2] < b[2] { a } else { b };
    let top = [deeper(a[0], b[0]), deeper(a[1], b[1])];
    let bottom = [shallower(a[2], b[2]), shallower(a[3], b[3])];
    let crosses_top = crosses(a, b);
    let crosses_bottom = crosses(&a[2..], &b[2..]);
    if top[0][2] >= bottom[0][2] && top[1][2] >= bottom[1][2] && !crosses_top && !crosses_bottom {
        return [0.; 3];
    }

    let mut poly = [[0.; 3]; 6];
    let mut n = 0;
    let mut push = |p| {
        poly[n] = p;
        n += 1;
    };
    let tip = |i: usize| {
        if a[i][2] > b[i + 2][2] {
            crossing(a, &b[2..])
        } else {
            crossing(b, &a[2..])
        }
    };
    if top[0][2] > bottom[0][2] {
        push(tip(0));
    } else {
        push(bottom[0]);
        if top[0][2] < bottom[0][2] {
            push(top[0]);
        }
    }
    if crosses_top {
        push(crossing(a, b));
    }
    if top[1][2] > bottom[1][2] {
        push(tip(1));
    } else {
        push(top[1]);
        if top[1][2] < bottom[1][2] {
            push(bottom[1]);
        }
    }
    if crosses_bottom {
        push(crossing(&a[2..], &b[2..]));
    }
    // Sum oriented triangles after shifting to a local origin. Using
    // absolute map coordinates here loses precision on thin contacts.
    let mut normal = [0.; 3];
    for k in 2..n {
        let tri = cross(diff(poly[k - 1], poly[0]), diff(poly[k], poly[0]));
        for c in 0..3 {
            normal[c] += tri[c] * 0.5;
        }
    }
    normal
}

fn face(cell: &Cell, axis: usize, plus: bool) -> Face {
    let corners = [[0, 2, 4, 6], [0, 1, 4, 5], [0, 1, 2, 3]][axis];
    let delta = usize::from(plus) << axis;
    corners.map(|c| cell.corners[c + delta])
}

// Half-cell conductance uses the original cell's full face center even
// where the common contact is only a small part of that face.
fn half(face: &Face, center: Point, normal: Point, perm: f64) -> f64 {
    let d = diff(
        std::array::from_fn(|c| (face[0][c] + face[1][c] + face[2][c] + face[3][c]) * 0.25),
        center,
    );
    let d2 = dot(d, d);
    if d2 == 0. {
        0.
    } else {
        perm * dot(d, normal).abs() / d2
    }
}

fn positive_integer(field: &str, s: &str) -> Result<usize, String> {
    s.parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| format!("invalid {field} index {s}"))
}

fn number(field: &str, s: &str) -> Result<f64, String> {
    crate::deck::num(s)
        .ok()
        .filter(|&v| v >= 0.)
        .ok_or_else(|| format!("invalid {field} value {s}"))
}

fn records<'a>(input: &'a Input, name: &str) -> impl Iterator<Item = &'a [String]> {
    input
        .keywords
        .get(name)
        .into_iter()
        .flatten()
        .filter(|r| !r.is_empty())
        .map(Vec::as_slice)
}

fn faults(input: &Input, dims: [usize; 3]) -> Result<Vec<[f64; 6]>, String> {
    let mut factors = HashMap::new();
    for r in records(input, "MULTFLT") {
        if r.len() != 2 || r[0].contains('*') {
            return Err("MULTFLT requires a named fault and one multiplier".into());
        }
        factors.insert(&r[0], (number("MULTFLT", &r[1])?, false));
    }
    let [nx, ny, nz] = dims;
    let mut values = vec![[1.; 6]; nx * ny * nz];
    for r in records(input, "FAULTS") {
        if r.len() != 8 {
            return Err("expected eight FAULTS fields".into());
        }
        let side = match r[7].as_str() {
            "X" | "X+" => 0,
            "Y" | "Y+" => 1,
            "Z" | "Z+" => 2,
            "X-" => 3,
            "Y-" => 4,
            "Z-" => 5,
            dir => return Err(format!("invalid FAULTS direction {dir}")),
        };
        let factor = match factors.get_mut(&r[0]) {
            Some((value, used)) => {
                *used = true;
                *value
            }
            None => 1.,
        };
        let range = |axis: usize| -> Result<_, String> {
            let first = positive_integer("FAULTS", &r[axis * 2 + 1])?;
            let last = positive_integer("FAULTS", &r[axis * 2 + 2])?;
            if first > last || last > dims[axis] {
                return Err("FAULTS box outside grid".into());
            }
            Ok(first - 1..last)
        };
        let (x, y, z) = (range(0)?, range(1)?, range(2)?);
        for k in z {
            for j in y.clone() {
                for i in x.clone() {
                    values[i + nx * (j + ny * k)][side] *= factor;
                }
            }
        }
    }
    if let Some((name, _)) = factors.iter().find(|(_, (_, used))| !*used) {
        return Err(format!("MULTFLT refers to unknown fault {name}"));
    }
    Ok(values)
}

fn region_pair(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn regions(input: &Input) -> Result<HashMap<(usize, usize), f64>, String> {
    let mut mult = HashMap::new();
    for r in records(input, "MULTREGT") {
        if r.len() != 6
            || !matches!(r[3].as_str(), "*" | "XYZ")
            || !matches!(r[4].as_str(), "*" | "ALL")
            || r[5] != "F"
        {
            return Err("MULTREGT requires all directions, all connections and FLUXNUM".into());
        }
        let a = positive_integer("MULTREGT", &r[0])?;
        let b = positive_integer("MULTREGT", &r[1])?;
        if a == b {
            return Err("MULTREGT same-region rule unsupported".into());
        }
        mult.insert(region_pair(a, b), number("MULTREGT", &r[2])?);
    }
    Ok(mult)
}

#[derive(Clone, Copy)]
struct Pinch {
    thin: f64,
    gap: f64,
}

fn pinch(input: &Input) -> Result<Option<Pinch>, String> {
    let Some(rows) = input.keywords.get("PINCH") else {
        return Ok(None);
    };
    let [r] = rows.as_slice() else {
        return Err("expected one PINCH record".into());
    };
    let mut params = ["0.001", "GAP", "1e20", "TOPBOT", "TOP"];
    for (dest, source) in params.iter_mut().zip(r) {
        if source != "*" {
            *dest = source;
        }
    }
    if r.len() > 5 || params[1] != "GAP" || params[3] != "TOPBOT" || params[4] != "TOP" {
        return Err("PINCH requires GAP TOPBOT TOP".into());
    }
    Ok(Some(Pinch {
        thin: number("PINCH", params[0])?,
        gap: number("PINCH", params[2])?,
    }))
}

fn vertical(a: &Cell, b: &Cell, pinch: Option<Pinch>) -> bool {
    let gaps: [f64; 4] = std::array::from_fn(|p| b.corners[p][2] - a.corners[p + 4][2]);
    gaps == [0.; 4] || pinch.is_some_and(|p| gaps.iter().any(|&v| v < p.gap))
}

fn thin(c: &[Point; 8], threshold: f64) -> bool {
    (0..4).map(|p| c[p + 4][2] - c[p][2]).sum::<f64>() <= 4. * threshold
}

/// Build a connection graph using the same logical input as `Grid::build`.
/// Additional lateral contacts and vertical bridges below 1e-6 in metric
/// transmissibility units are discarded, matching Flow's NNC threshold.
pub fn build(input: &Input, grid: &Grid) -> Result<Vec<Connection>, String> {
    let [nx, ny, nz] = grid.dims;
    if input.dims != grid.dims
        || nx.checked_mul(ny).and_then(|p| p.checked_mul(nz)) != Some(grid.local.len())
        || grid.local.len() != grid.corners.len()
    {
        return Err("inconsistent corner-point input and grid dimensions".into());
    }
    let plane = nx * ny;
    let n = plane * nz;
    let field = |name: &str| -> Result<&[f64], String> {
        let a = input.field(name)?;
        if a.len() != n {
            return Err(format!("{name} does not cover logical grid"));
        }
        Ok(a)
    };
    let act = field("ACTNUM")?;
    let ntg = field("NTG")?;
    let perm = [field("PERMX")?, field("PERMY")?, field("PERMZ")?];
    let multz = field("MULTZ")?;
    let flux = field("FLUXNUM")?;
    for c in &grid.cells {
        let g = c.global;
        if g >= n
            || perm.iter().any(|p| !p[g].is_finite() || p[g] < 0.)
            || !multz[g].is_finite()
            || multz[g] < 0.
            || flux[g].fract() != 0.
            || flux[g] < 0.
            || flux[g] > i32::MAX as f64
        {
            return Err(format!(
                "invalid permeability, MULTZ or FLUXNUM at cell {}",
                g.saturating_add(1)
            ));
        }
        if (0..4).any(|q| c.corners[q][2] > c.corners[q + 4][2]) {
            return Err(format!("negative corner thickness at cell {}", g + 1));
        }
    }
    let regions = regions(input)?;
    let fault = faults(input, grid.dims)?;
    let pinch = pinch(input)?;
    let mut edges = Vec::with_capacity(grid.cells.len() * 3);
    sweep(grid, act, pinch, |a, b, axis| {
        let (i, j) = (a.global, b.global);
        let pair = region_pair(flux[i] as usize, flux[j] as usize);
        let factor = regions.get(&pair).copied().unwrap_or(1.)
            * fault[i][axis]
            * fault[j][axis + 3]
            * if axis == 2 { multz[i] } else { 1. };
        if factor == 0. {
            return Ok(());
        }
        let p = face(a, axis, true);
        let q = face(b, axis, false);
        let normal = if axis == 2 {
            quad_normal(&p)
        } else {
            contact(&p, &q)
        };
        let k = |c: usize| perm[axis][c] * if axis == 2 { 1. } else { ntg[c] };
        let left = half(&p, a.center, normal, k(i));
        let right = half(&q, b.center, normal, k(j));
        if left <= 0. || right <= 0. {
            return Ok(());
        }
        let trans = METRIC * factor / (left.recip() + right.recip());
        if !trans.is_finite() {
            return Err(format!(
                "nonfinite transmissibility between {} and {}",
                i + 1,
                j + 1
            ));
        }
        // The plus face defines orientation. On a two-column model
        // a cross-layer contact can have exactly the opposite stride.
        let adjacent = j == i + [1, nx, plane][axis];
        if trans > 0. && (adjacent || trans >= 1e-6) {
            edges.push(Connection {
                a: i,
                b: j,
                axis,
                trans,
            });
        }
        Ok(())
    })?;
    Ok(edges)
}

fn sweep(
    grid: &Grid,
    act: &[f64],
    pinch: Option<Pinch>,
    mut link: impl FnMut(&Cell, &Cell, usize) -> Result<(), String>,
) -> Result<(), String> {
    let [nx, ny, _] = grid.dims;
    let plane = nx * ny;
    let n = grid.local.len();
    let cell = |g: usize| grid.cells.get(grid.local[g]);
    for col in 0..plane {
        // Sweep the neighboring column once. A faulted face may touch
        // several layers, so do not consume a neighbor on first contact.
        for (axis, step) in [1, nx].into_iter().enumerate() {
            if (col / step) % grid.dims[axis] + 1 == grid.dims[axis] {
                continue;
            }
            let edge = if axis == 0 { 2 } else { 1 };
            let mut start = col + step;
            for g in (col..n).step_by(plane) {
                let Some(a) = cell(g) else { continue };
                let i = 1 << axis;
                let ends_at_or_before = |c: &Cell, h: &Cell| {
                    c.corners[4][2] <= h.corners[i][2]
                        && c.corners[4 + edge][2] <= h.corners[i + edge][2]
                };
                while start < n && cell(start).is_none_or(|b| ends_at_or_before(b, a)) {
                    start += plane;
                }
                for h in (start..n).step_by(plane) {
                    let Some(b) = cell(h) else { continue };
                    if b.corners[0][2] >= a.corners[i + 4][2]
                        && b.corners[edge][2] >= a.corners[i + edge + 4][2]
                    {
                        break;
                    }
                    link(a, b, axis)?;
                }
            }
        }
        // An inactive layer is a barrier unless PINCH allows crossing it.
        // GAP can bridge a thick MINPV removal but only a thin ACTNUM hole.
        let mut upper = None;
        for g in (col..n).step_by(plane) {
            if let Some(lower) = cell(g) {
                if let Some(a) = upper {
                    if vertical(a, lower, pinch) {
                        link(a, lower, 2)?;
                    }
                }
                upper = Some(lower);
            } else if !pinch.is_some_and(|p| act[g] != 0. || thin(&grid.corners[g], p.thin)) {
                upper = None;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
