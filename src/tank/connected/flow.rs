//! Face transport, fully implicit well controls and conservative reporting.
use super::super::{
    inventory, solve::Solution, well::Mixture, ActiveControl, Control, Producer, NAMES,
};
use super::{Components, ConnectedBlackOil, LocalState, Setting, Simulator, State};

struct Cell {
    mix: Mixture,
    mobility: [f64; 3],
    density: [f64; 3],
    amount: Components,
}

impl Cell {
    fn new(model: &ConnectedBlackOil, i: usize, x: &[f64; 4]) -> Result<Self, String> {
        let [p, oil, water, gas] = *x;
        if !(model.min_pressure_pa..=model.max_pressure_pa).contains(&p) {
            return Err(format!("pressure {p} outside the solve interval"));
        }
        let amount = Components { oil, water, gas };
        amount.check("trial inventory")?;
        let mix = model.pvt.split(&model.tanks[i].rock, p, amount)?;
        let kr = model.relperm.values(mix.phase, mix.total[1], mix.total[2]);
        let mobility = std::array::from_fn(|k| kr[k] * mix.props.inv_b_mu[k]);
        let rho = model.density_kg_m3;
        let [bo, bw, bg] = mix.props.inv_b;
        let density = [
            bo * (rho.oil + mix.rs * rho.gas),
            bw * rho.water,
            bg * (rho.gas + mix.rv * rho.oil),
        ];
        if !density.iter().all(|v| v.is_finite()) {
            return Err("nonfinite phase density".into());
        }
        Ok(Self {
            mix,
            mobility,
            density,
            amount,
        })
    }

    /// At fixed end state every phase rate is linear in drawdown. Eliminate
    /// the well's scalar unknown before assembling the reservoir residual.
    fn produce(&self, well: Producer) -> (Components, Option<f64>, ActiveControl) {
        let p = self.mix.p;
        let slope =
            Components::totals(self.mobility, self.mix.rs, self.mix.rv) * well.connection_m3;
        let (floor, target, mode) = match well.control {
            Control::Bhp { pressure_pa } => (pressure_pa, None, ActiveControl::Bhp),
            Control::OilRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (
                min_bhp_pa,
                Some((rate_sm3_s, slope.oil)),
                ActiveControl::OilRate,
            ),
            Control::GasRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (
                min_bhp_pa,
                Some((rate_sm3_s, slope.gas)),
                ActiveControl::GasRate,
            ),
            Control::LiquidRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (
                min_bhp_pa,
                Some((rate_sm3_s, slope.oil + slope.water)),
                ActiveControl::LiquidRate,
            ),
        };
        if matches!(target, Some((0.0, _))) {
            return (Components::default(), Some(p), ActiveControl::Closed);
        }
        if p <= floor {
            return (Components::default(), Some(floor), ActiveControl::Closed);
        }
        let max_drawdown = p - floor;
        if let Some((q, prod)) = target {
            if prod * max_drawdown > q {
                let drawdown = q / prod;
                return (slope * drawdown, Some(p - drawdown), mode);
            }
            return (slope * max_drawdown, Some(floor), ActiveControl::BhpLimit);
        }
        (slope * max_drawdown, Some(floor), mode)
    }

    fn solution(self, setting: Setting) -> Result<Solution, String> {
        let (rate, bhp, control) = match setting.well {
            Some(well) => self.produce(well),
            None => (setting.withdrawal, None, ActiveControl::Prescribed),
        };
        rate.check("production rate")?;
        let m = self.mix;
        Ok(Solution {
            p: m.p,
            pv: m.pv,
            s: m.total,
            rs: m.rs,
            rv: m.rv,
            phase: m.phase,
            inv_b: m.props.inv_b,
            rate,
            bhp,
            control,
            residual: (m.total.iter().sum::<f64>() - 1.0) * m.pv,
            iterations: 0,
        })
    }
}

// One face, three independently upwinded phases. The component transported
// with a host phase always comes from the same side as that host phase.
fn flux(a: &Cell, b: &Cell, trans: f64, depth_difference: f64, water_only: bool) -> Components {
    let mut up = [a; 3];
    let mut rate = [0.0; 3];
    for k in 0..3 {
        if water_only && k != 1 {
            continue;
        }
        let dp =
            (a.mix.p - b.mix.p) - 0.5 * (a.density[k] + b.density[k]) * 9.80665 * depth_difference;
        up[k] = if dp >= 0.0 { a } else { b };
        rate[k] = trans * up[k].mobility[k] * dp;
    }
    Components::totals(rate, up[0].mix.rs, up[2].mix.rv)
}

pub(super) struct Trial {
    pub residual: Vec<f64>,
    cells: Vec<Solution>,
    rates: Vec<Components>,
    inflow: Vec<Components>,
    aquifer_volumes: Vec<f64>,
}

impl Simulator<'_> {
    pub(super) fn evaluate(
        &self,
        x: &[f64],
        scale: &[f64],
        settings: &[Setting],
        dt: f64,
    ) -> Result<Trial, String> {
        let m = self.model;
        let (states, remainder) = x.as_chunks::<4>();
        debug_assert!(remainder.is_empty());
        let cells = states
            .iter()
            .enumerate()
            .map(|(i, v)| Cell::new(m, i, v))
            .collect::<Result<Vec<_>, _>>()?;
        let mut inflow = vec![Components::default(); cells.len()];
        let mut rates = vec![];
        for (&(i, j), e) in self.edges.iter().zip(&m.connections) {
            let (a, b) = (&m.tanks[i], &m.tanks[j]);
            let rate = flux(
                &cells[i],
                &cells[j],
                e.transmissibility_m3,
                a.depth_m - b.depth_m,
                a.aquifer || b.aquifer,
            );
            let transfer = rate * dt;
            inflow[i] = inflow[i] - transfer;
            inflow[j] = inflow[j] + transfer;
            rates.push(rate);
        }
        let mut aquifer_volumes = vec![];
        for (k, &i) in self.boundaries.iter().enumerate() {
            let dw = m.aquifers[k].transfer(&self.state.aquifers[k], cells[i].mix.p, dt);
            inflow[i].water += dw;
            aquifer_volumes.push(dw);
        }
        let mut residual = Vec::with_capacity(x.len());
        let mut solutions = vec![];
        for (i, cell) in cells.into_iter().enumerate() {
            let old = &self.state.tanks[i].state;
            let amount = cell.amount;
            let local = cell.solution(settings[i])?;
            let balance =
                amount - old.inventory_sm3 + (local.rate - settings[i].injection) * dt - inflow[i];
            residual.push(local.residual / local.pv);
            for (k, value) in balance.values().iter().enumerate() {
                residual.push(value / scale[4 * i + k + 1]);
            }
            solutions.push(local);
        }
        if residual.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite coupled residual".into());
        }
        Ok(Trial {
            residual,
            cells: solutions,
            rates,
            inflow,
            aquifer_volumes,
        })
    }

    /// Reconstruct the stored components from the final normalized phases
    /// and audit every local and global ledger before changing any state.
    pub(super) fn accept(
        &self,
        trial: Trial,
        iterations: u32,
        settings: &[Setting],
        dt: f64,
        time_s: f64,
    ) -> Result<State, String> {
        let mut next = State {
            time_s,
            newton_iterations: iterations,
            tanks: self.state.tanks.clone(),
            connections: self.state.connections.clone(),
            ..State::default()
        };
        for (edge, rate) in next.connections.iter_mut().zip(trial.rates) {
            edge.rate_sm3_s = rate;
            edge.transfer_sm3 = edge.transfer_sm3 + rate * dt;
            if edge.transfer_sm3.values().iter().any(|v| !v.is_finite()) {
                return Err("nonfinite cumulative connection transfer".into());
            }
        }
        for (k, dw) in trial.aquifer_volumes.into_iter().enumerate() {
            let a = self.model.aquifers[k].finish(&self.state.aquifers[k], dw)?;
            next.inventory_sm3.water += a.water_sm3;
            next.aquifers.push(a);
        }
        for (i, solution) in trial.cells.into_iter().enumerate() {
            let cell = &mut next.tanks[i];
            let old = &cell.state;
            let s = solution.accept(iterations)?;
            let end = inventory(s.s, s.pv, s.inv_b, s.rs, s.rv);
            let injection = settings[i].injection * dt;
            let production = s.rate * dt;
            let injected = old.injected_sm3 + injection;
            let produced = old.produced_sm3 + production;
            cell.net_inflow_sm3 = cell.net_inflow_sm3 + trial.inflow[i];
            let step = end - old.inventory_sm3 + production - injection - trial.inflow[i];
            let balance = end - self.initial[i] + produced - injected - cell.net_inflow_sm3;
            check_balance(
                &cell.id,
                self.initial[i] + injected,
                end,
                produced,
                step,
                balance,
            )?;
            next.inventory_sm3 = next.inventory_sm3 + end;
            next.injected_sm3 = next.injected_sm3 + injected;
            next.produced_sm3 = next.produced_sm3 + produced;
            let [so, sw, sg] = s.s;
            cell.state = LocalState {
                time_s,
                pressure_pa: s.p,
                pore_volume_m3: s.pv,
                so,
                sw,
                sg,
                rs: s.rs,
                rv: s.rv,
                phase: s.phase,
                inventory_sm3: end,
                injection_sm3_s: settings[i].injection,
                production_sm3_s: s.rate,
                injected_sm3: injected,
                produced_sm3: produced,
                step_error_sm3: step,
                balance_error_sm3: balance,
                bhp_pa: s.bhp,
                active_control: s.control,
                pressure_iterations: iterations,
                volume_residual_m3: s.residual,
            };
        }
        // Internal face and aquifer transfers must cancel without including
        // either in this independent calculation.
        let old = &self.state;
        next.step_error_sm3 = next.inventory_sm3 - old.inventory_sm3
            + (next.produced_sm3 - old.produced_sm3)
            - (next.injected_sm3 - old.injected_sm3);
        next.balance_error_sm3 =
            next.inventory_sm3 - self.first_total + next.produced_sm3 - next.injected_sm3;
        check_balance(
            "field",
            self.first_total + next.injected_sm3,
            next.inventory_sm3,
            next.produced_sm3,
            next.step_error_sm3,
            next.balance_error_sm3,
        )?;
        Ok(next)
    }
}

fn check_balance(
    name: &str,
    available: Components,
    end: Components,
    produced: Components,
    step: Components,
    cumulative: Components,
) -> Result<(), String> {
    end.check("reconstructed inventory")?;
    produced.check("cumulative production")?;
    available.check("initial plus injected volume")?;
    for (k, component) in NAMES.iter().enumerate() {
        let scale = available.values()[k]
            .max(end.values()[k])
            .max(produced.values()[k])
            .max(1.0);
        let errors = [step.values()[k], cumulative.values()[k]];
        if errors
            .iter()
            .any(|v| !v.is_finite() || v.abs() > 1e-10 * scale)
        {
            return Err(format!(
                "{name} {component} closure failed, step and cumulative {errors:?} standard m3"
            ));
        }
    }
    Ok(())
}
