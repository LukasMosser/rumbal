//! Isothermal dry gas balance at constant gas-filled volume. See docs/gas.md.
//! Pressures are absolute Pa. All sm3 volumes must use the same reference state.
use crate::positive;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ZPoint {
    pub pressure_pa: f64,
    pub z: f64,
}

impl ZPoint {
    fn y(&self) -> f64 {
        self.pressure_pa / self.z
    }
}

/// Compressibility factor at fixed temperature and composition.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "model", rename_all = "snake_case", deny_unknown_fields)]
pub enum Z {
    Ideal {},
    /// Linear interpolation in absolute pressure, without extrapolation.
    Table {
        points: Vec<ZPoint>,
    },
}

impl Z {
    fn validate(&self) -> Result<(), String> {
        if let Self::Table { points } = self {
            if points.len() < 2 {
                return Err("Z table needs at least two points".into());
            }
            for (i, point) in points.iter().enumerate() {
                positive("Z table pressure_pa", point.pressure_pa)?;
                positive("Z table z", point.z)?;
                positive("Z table p/Z", point.y())?;
                if i > 0 {
                    let prev = &points[i - 1];
                    if point.pressure_pa <= prev.pressure_pa || point.y() <= prev.y() {
                        return Err(format!(
                            "Z table pressure and p/Z must increase at index {i}"
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    fn at(&self, p: f64) -> Result<f64, String> {
        positive("pressure_pa", p)?;
        let Self::Table { points } = self else {
            return Ok(1.0);
        };
        let i = points.partition_point(|v| v.pressure_pa < p);
        if i < points.len() && points[i].pressure_pa == p {
            return Ok(points[i].z);
        }
        if i == 0 || i == points.len() {
            return Err(format!("pressure {p} Pa is outside the Z table"));
        }
        let (a, b) = (&points[i - 1], &points[i]);
        let t = (p - a.pressure_pa) / (b.pressure_pa - a.pressure_pa);
        Ok((1.0 - t) * a.z + t * b.z)
    }

    fn pressure(&self, y: f64) -> Result<f64, String> {
        positive("target p/Z", y)?;
        let Self::Table { points } = self else {
            return Ok(y);
        };
        let i = points.partition_point(|v| v.y() < y);
        if i < points.len() && points[i].y() == y {
            return Ok(points[i].pressure_pa);
        }
        if i == 0 || i == points.len() {
            // Multiplication by the remaining fraction may round past an endpoint.
            let end = &points[i.min(points.len() - 1)];
            if (y - end.y()).abs() <= 8.0 * f64::EPSILON * end.y() {
                return Ok(end.pressure_pa);
            }
            return Err(format!("target p/Z {y} Pa is outside the Z table"));
        }
        let (a, b) = (&points[i - 1], &points[i]);
        // Invert p / Z(p) exactly for linear Z. Interpolating p against p/Z
        // directly would describe a different fluid.
        let r = (y - a.y()) / (b.y() - a.y());
        let t = r * a.z / (r * a.z + (1.0 - r) * b.z);
        Ok(a.pressure_pa + (b.pressure_pa - a.pressure_pa) * t)
    }
}

fn check_production(volumes: impl Iterator<Item = f64>) -> Result<(), String> {
    let mut prev = 0.0;
    for (i, x) in volumes.enumerate() {
        if !x.is_finite() || x < prev {
            return Err(format!(
                "cumulative_production_sm3 must be finite, nonnegative and nondecreasing at index {i}"
            ));
        }
        prev = x;
    }
    Ok(())
}

/// Forecast at prescribed cumulative production values.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Gas {
    pub schema_version: u32,
    pub initial_pressure_pa: f64,
    pub initial_gas_sm3: f64,
    pub z: Z,
    pub cumulative_production_sm3: Vec<f64>,
}

#[derive(Debug, Serialize)]
pub struct GasReport {
    pub initial_p_over_z_pa: f64,
    pub max_abs_relative_balance_error: f64,
    pub rows: Vec<GasRow>,
}

#[derive(Debug, Serialize)]
pub struct GasRow {
    pub cumulative_production_sm3: f64,
    pub remaining_gas_sm3: f64,
    pub pressure_pa: f64,
    pub z: f64,
    pub p_over_z_pa: f64,
    pub balance_error_sm3: f64,
}

impl Gas {
    pub fn validate(&self) -> Result<(), String> {
        self.run().map(drop)
    }

    pub fn run(&self) -> Result<GasReport, String> {
        crate::check_version(self.schema_version)?;
        self.z.validate()?;
        let g = self.initial_gas_sm3;
        positive("initial_gas_sm3", g)?;
        let y0 = self.initial_pressure_pa / self.z.at(self.initial_pressure_pa)?;
        positive("initial p/Z", y0)?;
        if self.cumulative_production_sm3.is_empty() {
            return Err("provide at least one cumulative production value".into());
        }
        check_production(self.cumulative_production_sm3.iter().copied())?;
        let mut rows = Vec::with_capacity(self.cumulative_production_sm3.len());
        let mut max_error = 0.0_f64;
        for (i, &gp) in self.cumulative_production_sm3.iter().enumerate() {
            if gp >= g {
                return Err(format!(
                    "production at index {i} must be below initial_gas_sm3"
                ));
            }
            let fraction = (g - gp) / g;
            let p = if gp == 0.0 {
                self.initial_pressure_pa
            } else {
                self.z
                    .pressure(y0 * fraction)
                    .map_err(|e| format!("production index {i}: {e}"))?
            };
            let z = self.z.at(p)?;
            let y = p / z;
            positive("reconstructed p/Z", y)?;
            let error = y / y0 - fraction;
            if !error.is_finite() || error.abs() > 1e-11 {
                return Err(format!("gas inventory closure failed at index {i}"));
            }
            max_error = max_error.max(error.abs());
            rows.push(GasRow {
                cumulative_production_sm3: gp,
                remaining_gas_sm3: g - gp,
                pressure_pa: p,
                z,
                p_over_z_pa: y,
                balance_error_sm3: g * error,
            });
        }
        Ok(GasReport {
            initial_p_over_z_pa: y0,
            max_abs_relative_balance_error: max_error,
            rows,
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Observation {
    pub cumulative_production_sm3: f64,
    pub pressure_pa: f64,
}

/// Estimate initial inventory from an unweighted straight-line p/Z fit.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GasHistory {
    pub schema_version: u32,
    pub z: Z,
    pub observations: Vec<Observation>,
}

#[derive(Debug, Serialize)]
pub struct GasHistoryReport {
    pub estimated_initial_gas_sm3: f64,
    pub intercept_pa: f64,
    pub slope_pa_per_sm3: f64,
    pub r_squared: f64,
    pub rmse_pa: f64,
    pub rows: Vec<GasHistoryRow>,
}

#[derive(Debug, Serialize)]
pub struct GasHistoryRow {
    pub cumulative_production_sm3: f64,
    pub p_over_z_pa: f64,
    pub fitted_p_over_z_pa: f64,
    pub residual_pa: f64,
}

impl GasHistory {
    pub fn validate(&self) -> Result<(), String> {
        self.run().map(drop)
    }

    pub fn run(&self) -> Result<GasHistoryReport, String> {
        crate::check_version(self.schema_version)?;
        self.z.validate()?;
        let obs = &self.observations;
        if obs.len() < 2 {
            return Err("gas history needs at least two observations".into());
        }
        check_production(obs.iter().map(|v| v.cumulative_production_sm3))?;
        let x_max = obs[obs.len() - 1].cumulative_production_sm3;
        let x_min = obs[0].cumulative_production_sm3;
        let x_span = x_max - x_min;
        if x_span <= 64.0 * f64::EPSILON * x_max {
            return Err("gas history needs distinct production values".into());
        }
        let mut data = Vec::with_capacity(obs.len());
        let mut y_scale = 0.0_f64;
        for (i, v) in obs.iter().enumerate() {
            let z = self
                .z
                .at(v.pressure_pa)
                .map_err(|e| format!("observation {i}: {e}"))?;
            let y = v.pressure_pa / z;
            positive("observed p/Z", y)?;
            y_scale = y_scale.max(y);
            data.push(((v.cumulative_production_sm3 - x_min) / x_span, y));
        }
        // Subtract the largest p/Z before scaling so a small observed decline
        // retains its significant digits. Center both variables for the fit.
        let n = obs.len() as f64;
        let x_mean = data.iter().map(|&(x, _)| x).sum::<f64>() / n;
        let scaled = |y: f64| (y - y_scale) / y_scale;
        let y_mean = data.iter().map(|&(_, y)| scaled(y)).sum::<f64>() / n;
        let (mut xx, mut xy, mut yy) = (0.0, 0.0, 0.0);
        for &(x, y) in &data {
            let (dx, dy) = (x - x_mean, scaled(y) - y_mean);
            xx += dx * dx;
            xy += dx * dy;
            yy += dy * dy;
        }
        let slope = xy / xx;
        if !slope.is_finite() || slope >= -64.0 * f64::EPSILON || yy == 0.0 {
            return Err("gas history needs a resolvable negative p/Z trend".into());
        }
        let a = (1.0 + y_mean - slope * (x_mean + x_min / x_span)) * y_scale;
        let b = slope * y_scale / x_span;
        let g = -a / b;
        positive("fitted p/Z intercept", a)?;
        positive("decline per standard cubic metre", -b)?;
        if !g.is_finite() || g <= x_max {
            return Err("fitted inventory must be finite and above all production values".into());
        }
        let mut rows = Vec::with_capacity(obs.len());
        let mut sse = 0.0;
        for (&(x, y), v) in data.iter().zip(obs) {
            let predicted = y_mean + slope * (x - x_mean);
            let fitted = (1.0 + predicted) * y_scale;
            positive("fitted p/Z", fitted)?;
            let residual = scaled(y) - predicted;
            sse += residual.powi(2);
            rows.push(GasHistoryRow {
                cumulative_production_sm3: v.cumulative_production_sm3,
                p_over_z_pa: y,
                fitted_p_over_z_pa: fitted,
                residual_pa: residual * y_scale,
            });
        }
        Ok(GasHistoryReport {
            estimated_initial_gas_sm3: g,
            intercept_pa: a,
            slope_pa_per_sm3: b,
            r_squared: 1.0 - sse / yy,
            rmse_pa: (sse / n).sqrt() * y_scale,
            rows,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(value: f64, expected: f64) {
        assert!(
            (value - expected).abs() <= 1e-12 * expected.abs().max(1.0),
            "expected {expected}, got {value}"
        );
    }

    fn forecast() -> Gas {
        let crate::Case::Gas(case) =
            serde_json::from_str(include_str!("../examples/gas.json")).unwrap()
        else {
            panic!("unexpected example kind")
        };
        case
    }

    fn history() -> GasHistory {
        let crate::Case::GasHistory(case) =
            serde_json::from_str(include_str!("../examples/gas_history.json")).unwrap()
        else {
            panic!("unexpected example kind")
        };
        case
    }

    #[test]
    fn ideal_gas_pressure_scales_with_moles_including_near_exhaustion() {
        let mut case = forecast();
        case.z = Z::Ideal {};
        case.cumulative_production_sm3 = vec![0., 50e6, 50e6, 100e6 - 1.];
        let result = case.run().unwrap();
        for (row, expected) in result.rows.iter().zip([20e6, 10e6, 10e6, 0.2]) {
            near(row.pressure_pa, expected);
            near(row.remaining_gas_sm3 + row.cumulative_production_sm3, 100e6);
        }
    }

    #[test]
    fn tabulated_z_interpolates_z_and_inverts_the_same_model() {
        // Upper segment Z = 0.6 + 0.02 p, lower Z = 1 - 0.02 p, p in MPa.
        let result = forecast().run().unwrap();
        let expected_mpa = [20., 9. / 0.7, 10., 10. / 1.2, 6. / 1.12];
        assert_eq!(result.rows.len(), expected_mpa.len());
        for (row, pressure) in result.rows.iter().zip(expected_mpa) {
            near(row.pressure_pa, pressure * 1e6);
            let gas_by_eos = 100e6 * row.pressure_pa / row.z / 20e6;
            near(gas_by_eos + row.cumulative_production_sm3, 100e6);
        }
        assert!(result.max_abs_relative_balance_error < 1e-14);
    }

    #[test]
    fn pressure_round_trip_includes_knots_and_endpoints() {
        let z = forecast().z;
        for i in 0..=300 {
            let p = 5e6 + 50_000. * i as f64;
            near(z.pressure(p / z.at(p).unwrap()).unwrap(), p);
        }
    }

    #[test]
    fn regression_reproduces_hand_calculated_residuals() {
        // Noise (+1, -1, -1, +1) times 0.1 MPa is orthogonal to 1 and Gp.
        let fit = history().run().unwrap();
        near(fit.estimated_initial_gas_sm3, 100e6);
        near(fit.intercept_pa, 20e6);
        near(fit.slope_pa_per_sm3, -0.2);
        near(fit.rmse_pa, 1e5);
        near(fit.r_squared, 20. / 20.04);
        for (row, sign) in fit.rows.iter().zip([1., -1., -1., 1.]) {
            near(row.residual_pa, sign * 1e5);
        }
    }

    #[test]
    fn history_with_nonideal_gas_and_no_initial_sample_recovers_inventory() {
        let mut case = history();
        case.z = forecast().z;
        case.observations = [(25e6, 9e6 / 0.7), (37.5e6, 10e6), (50e6, 10e6 / 1.2)]
            .into_iter()
            .map(|(cumulative_production_sm3, pressure_pa)| Observation {
                cumulative_production_sm3,
                pressure_pa,
            })
            .collect();
        let fit = case.run().unwrap();
        near(fit.estimated_initial_gas_sm3, 100e6);
        near(fit.r_squared, 1.);
    }

    #[test]
    fn exact_small_decline_preserves_slope() {
        let mut case = history();
        for (i, v) in case.observations.iter_mut().enumerate() {
            v.pressure_pa = 20e6 - (i as f64) / 65_536.;
            v.cumulative_production_sm3 = 1.0e10 + i as f64;
        }
        let fit = case.run().unwrap();
        near(-65_536. * fit.slope_pa_per_sm3, 1.);
        near(fit.estimated_initial_gas_sm3, 1.0e10 + 20e6 * 65_536.);
    }

    #[test]
    fn no_extrapolation_or_impossible_withdrawals() {
        for values in [
            vec![],
            vec![-1.],
            vec![5., 3.],
            vec![75e6],
            vec![100e6],
            vec![f64::NAN],
        ] {
            let mut case = forecast();
            case.cumulative_production_sm3 = values;
            assert!(case.validate().is_err());
            assert!(case.run().is_err());
        }
        let mut case = forecast();
        case.initial_pressure_pa = 25e6;
        assert!(case.validate().is_err());
        case.z = Z::Ideal {};
        case.cumulative_production_sm3 = vec![100e6];
        assert!(case.validate().is_err());
    }

    #[test]
    fn rejects_noninvertible_or_malformed_tables() {
        for (p, z) in [
            (10e6, 1.),
            (20e6, 1.6),
            (20e6, 2.),
            (20e6, 0.),
            (20e6, f64::NAN),
        ] {
            let mut case = forecast();
            let Z::Table { points } = &mut case.z else {
                unreachable!()
            };
            points[2] = ZPoint { pressure_pa: p, z };
            assert!(case.validate().is_err());
        }
        assert!(Z::Table { points: vec![] }.validate().is_err());
    }

    #[test]
    fn invalid_history_cannot_imply_infinite_or_negative_inventory() {
        let mut case = history();
        case.observations.truncate(2);
        case.observations[1].pressure_pa = 21e6;
        assert!(case.run().is_err());
        case.observations[1].pressure_pa = case.observations[0].pressure_pa;
        assert!(case.run().is_err());
        case.observations[1].cumulative_production_sm3 = 0.;
        assert!(case.validate().is_err());
        case.observations.truncate(1);
        assert!(case.validate().is_err());
    }

    #[test]
    fn strict_json_rejects_unknown_z_fields() {
        assert!(serde_json::from_str::<Z>(r#"{"model":"ideal","points":[]}"#).is_err());
    }
}
