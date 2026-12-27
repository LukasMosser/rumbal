//! Dense reference solver. The unknowns at each node are pressure and the
//! three *component amounts*. Phase changes do not change the unknown set.
use super::{Setting, Simulator, State};

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

// A multiphase upwind Jacobian is generally nonsymmetric. Use elimination
// with partial pivoting on equations and variables scaled before assembly.
pub(crate) fn direction(mut a: Vec<Vec<f64>>, residual: &[f64]) -> Result<Vec<f64>, String> {
    let n = residual.len();
    let mut rhs: Vec<_> = residual.iter().map(|v| -v).collect();
    for j in 0..n {
        let k = (j..n)
            .max_by(|&i, &k| a[i][j].abs().total_cmp(&a[k][j].abs()))
            .unwrap();
        a.swap(j, k);
        rhs.swap(j, k);
        let pivot = a[j][j];
        if !pivot.is_finite() || pivot.abs() < 1e-14 {
            return Err(format!(
                "singular coupled Jacobian at column {j}, check pressure storage and constraints"
            ));
        }
        let (top, remaining) = a.split_at_mut(j + 1);
        let pivot_row = &top[j];
        for (row, i) in remaining.iter_mut().zip(j + 1..n) {
            let factor = row[j] / pivot;
            if factor == 0.0 {
                continue;
            }
            for (entry, leading) in row[j + 1..].iter_mut().zip(&pivot_row[j + 1..]) {
                *entry -= factor * leading;
            }
            rhs[i] -= factor * rhs[j];
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            rhs[i] -= a[i][j] * rhs[j];
        }
        rhs[i] /= a[i][i];
        if !rhs[i].is_finite() {
            return Err("nonfinite coupled Newton update".into());
        }
    }
    Ok(rhs)
}

impl Simulator<'_> {
    pub(super) fn solve(&self, dt: f64, settings: &[Setting], time: f64) -> Result<State, String> {
        let m = self.model;
        let mut x = vec![];
        let mut scale = vec![];
        for t in &self.state.tanks {
            let old = &t.state;
            let p = old.pressure_pa;
            let b = m.pvt.properties(p, old.rs, old.rv)?.inv_b;
            x.push(p);
            scale.push(p);
            for (u, inv_b) in old.inventory_sm3.values().into_iter().zip(b) {
                x.push(u);
                let amount = (old.pore_volume_m3 * inv_b).max(u);
                crate::positive("Newton volume scale", amount)?;
                scale.push(amount);
            }
        }
        let n = x.len();
        let eval = |y: &[f64]| self.evaluate(y, &scale, settings, dt);
        let mut current = eval(&x)?;
        for iter in 0..=40 {
            let error = norm(&current.residual);
            let mut a = vec![vec![0.0; n]; n];
            let mut y = x.clone();
            for j in 0..n {
                let pressure = j % 4 == 0;
                let (min, max) = if pressure {
                    (m.min_pressure_pa, m.max_pressure_pa)
                } else {
                    (0.0, f64::INFINITY)
                };
                // Centered away from bounds. Near phase or flow switches the
                // local secant interval shrinks as the residual decreases.
                let h = scale[j] * (0.01 * error).clamp(2e-8, 1e-6);
                let (l, r) = ((x[j] - h).max(min), (x[j] + h).min(max));
                y[j] = l;
                let left = if l == x[j] { None } else { Some(eval(&y)?) };
                y[j] = r;
                let right = if r == x[j] { None } else { Some(eval(&y)?) };
                y[j] = x[j];
                let low = &left.as_ref().unwrap_or(&current).residual;
                let high = &right.as_ref().unwrap_or(&current).residual;
                for i in 0..n {
                    a[i][j] = (high[i] - low[i]) * (scale[j] / (r - l));
                }
            }
            let delta = direction(a, &current.residual)?;
            // A pore-volume-scaled residual can be small while the first trace
            // of oil entering a water-filled cell fails its component ledger.
            // Audit before declaring convergence. A rejection can only be
            // refined by another residual-decreasing update on this same step.
            let rejection = if error <= 3e-14 && norm(&delta) <= 2e-11 {
                match self.accept(current, iter, settings, dt, time) {
                    Ok(state) => return Ok(state),
                    Err(reason) => Some(reason),
                }
            } else {
                None
            };
            let mut fraction = 1.0;
            loop {
                // Protect the phase split against negative trial amounts.
                // Clamped trials must still solve every conservation equation.
                for j in 0..n {
                    let value = x[j] + fraction * delta[j] * scale[j];
                    y[j] = if j % 4 == 0 {
                        value.clamp(m.min_pressure_pa, m.max_pressure_pa)
                    } else {
                        value.max(0.0)
                    };
                }
                if let Ok(trial) = eval(&y) {
                    if norm(&trial.residual) < error * (1.0 - 1e-4 * fraction) {
                        current = trial;
                        x = y;
                        break;
                    }
                }
                fraction *= 0.5;
                if fraction < 1e-10 {
                    if let Some(reason) = rejection {
                        return Err(reason);
                    }
                    return Err(format!("coupled Newton stalled at iteration {iter}, residual {error:e}, check pressure bounds and transfers"));
                }
            }
        }
        Err(format!(
            "coupled Newton limit, residual {:e}",
            norm(&current.residual)
        ))
    }
}
