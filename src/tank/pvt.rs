//! Isothermal, zero-capillary-pressure material properties in SI.
//! Validate the tables for the entire solve interval before querying them.
use crate::positive;
use serde::{Deserialize, Serialize};

// Allow for roundoff in ratios recovered from standard component volumes,
// unit conversions and interpolation at a bubble or dew point.
pub(super) const RATIO_TOL: f64 = 32.0 * f64::EPSILON;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Rock {
    pub reference_pressure_pa: f64,
    pub pore_volume_m3: f64,
    pub compressibility_pa_inv: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pvt {
    pub oil: Oil,
    pub gas: Gas,
    pub water: Water,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields, tag = "model", rename_all = "snake_case")]
pub enum Oil {
    Dead { points: Vec<Point> },
    Live { branches: Vec<OilBranch> },
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields, tag = "model", rename_all = "snake_case")]
pub enum Gas {
    Dry { points: Vec<Point> },
    Wet { branches: Vec<GasBranch> },
}

/// b is the formation volume factor B, in local m³ per standard m³.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Point {
    pub pressure_pa: f64,
    pub b: f64,
    pub viscosity_pa_s: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OilBranch {
    pub rs: f64,
    /// Starts at bubble pressure, followed by higher pressures at fixed Rs.
    pub points: Vec<Point>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GasBranch {
    pub pressure_pa: f64,
    /// Starts at saturated Rv and ends at zero.
    pub points: Vec<GasPoint>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GasPoint {
    pub rv: f64,
    pub b: f64,
    pub viscosity_pa_s: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Water {
    pub reference_pressure_pa: f64,
    pub b: f64,
    pub compressibility_pa_inv: f64,
    pub viscosity_pa_s: f64,
    pub viscosibility_pa_inv: f64,
}

/// Order is oil, water, gas. Multiply inv_b_mu by relative permeability
/// to obtain the standard-volume mobility of each phase's principal component.
#[derive(Debug, Clone, Copy)]
pub struct Properties {
    pub inv_b: [f64; 3],
    pub inv_b_mu: [f64; 3],
}

fn quadratic(x: f64) -> f64 {
    1.0 + x * (1.0 + 0.5 * x)
}

fn check_interval(min: f64, max: f64) -> Result<(), String> {
    positive("minimum pressure", min)?;
    if !max.is_finite() || max <= min {
        return Err("maximum pressure must be finite and above the minimum".into());
    }
    Ok(())
}

fn check_compression(p0: f64, c: f64, min: f64) -> Result<(), String> {
    positive("reference_pressure_pa", p0)?;
    if !c.is_finite() || c < 0.0 || c * (min - p0) <= -1.0 {
        return Err("compressibility must be finite, nonnegative and keep c Δp > −1".into());
    }
    Ok(())
}

impl Rock {
    pub fn validate(&self, min_pa: f64, max_pa: f64) -> Result<(), String> {
        check_interval(min_pa, max_pa)?;
        check_compression(
            self.reference_pressure_pa,
            self.compressibility_pa_inv,
            min_pa,
        )?;
        positive("pore_volume_m3", self.pore_volume_m3)?;
        positive("minimum pore volume", self.volume(min_pa))?;
        positive("maximum pore volume", self.volume(max_pa))
    }

    pub fn volume(&self, p: f64) -> f64 {
        self.pore_volume_m3
            * quadratic(self.compressibility_pa_inv * (p - self.reference_pressure_pa))
    }
}

impl Water {
    fn values(&self, p: f64) -> [f64; 2] {
        let dp = p - self.reference_pressure_pa;
        let c = self.compressibility_pa_inv;
        [
            quadratic(dp * c) / self.b,
            quadratic(dp * (c - self.viscosibility_pa_inv)) / (self.b * self.viscosity_pa_s),
        ]
    }
}

fn reciprocal_pair(b: f64, mu: f64) -> [f64; 2] {
    [b.recip(), (b * mu).recip()]
}

fn check_pair(b: f64, mu: f64) -> Result<(), String> {
    positive("formation volume factor b", b)?;
    positive("viscosity_pa_s", mu)?;
    let [inv_b, inv_b_mu] = reciprocal_pair(b, mu);
    positive("1/B", inv_b)?;
    positive("1/(B mu)", inv_b_mu)
}

fn increasing<T>(rows: &[T], x: impl Fn(&T) -> f64, axis: &str) -> Result<(), String> {
    if rows.len() < 2 || rows.windows(2).any(|pair| x(&pair[0]) >= x(&pair[1])) {
        return Err(format!(
            "{axis} requires at least two strictly ordered values"
        ));
    }
    Ok(())
}

fn check_points(points: &[Point]) -> Result<(), String> {
    increasing(points, |v| v.pressure_pa, "increasing PVT pressure")?;
    for point in points {
        positive("PVT pressure_pa", point.pressure_pa)?;
        check_pair(point.b, point.viscosity_pa_s)?;
    }
    Ok(())
}

fn check_range(first: f64, last: f64, min: f64, max: f64) -> Result<(), String> {
    if first - min > 16.0 * f64::EPSILON * first || max - last > 16.0 * f64::EPSILON * last {
        return Err(format!(
            "PVT pressure range [{first}, {last}] does not cover [{min}, {max}] Pa"
        ));
    }
    Ok(())
}

fn check_simple(points: &[Point], min: f64, max: f64) -> Result<(), String> {
    check_points(points)?;
    check_range(
        points[0].pressure_pa,
        points[points.len() - 1].pressure_pa,
        min,
        max,
    )
}

fn bubble(branch: &OilBranch) -> f64 {
    branch.points[0].pressure_pa
}

fn check_live(branches: &[OilBranch], min: f64, max: f64) -> Result<(), String> {
    increasing(branches, |row| row.rs, "increasing Rs")?;
    if branches[0].rs != 0.0 {
        return Err("first live oil branch must start at Rs = 0".into());
    }
    for row in branches {
        if !row.rs.is_finite() {
            return Err("non-finite Rs".into());
        }
        check_points(&row.points)?;
    }
    increasing(branches, bubble, "increasing bubble pressure")?;
    check_range(
        bubble(&branches[0]),
        bubble(&branches[branches.len() - 1]),
        min,
        max,
    )?;
    for pair in branches.windows(2) {
        // Both branches participate for Rs infinitesimally above the lower
        // knot, where pressure above bubble point is largest.
        let required = max - bubble(&pair[0]);
        for branch in pair {
            let end = branch.points[branch.points.len() - 1].pressure_pa;
            if end - bubble(branch) + 16.0 * f64::EPSILON * end < required {
                return Err(format!(
                    "Rs = {} branch needs {required} Pa above bubble point",
                    branch.rs
                ));
            }
        }
    }
    Ok(())
}

fn check_wet(branches: &[GasBranch], min: f64, max: f64) -> Result<(), String> {
    increasing(
        branches,
        |row| row.pressure_pa,
        "increasing wet gas pressure",
    )?;
    for row in branches {
        positive("gas pressure_pa", row.pressure_pa)?;
        increasing(&row.points, |v| -v.rv, "decreasing Rv")?;
        if row.points[row.points.len() - 1].rv != 0.0 {
            return Err("wet gas branches must end at Rv = 0".into());
        }
        for point in &row.points {
            if !point.rv.is_finite() {
                return Err("non-finite Rv".into());
            }
            check_pair(point.b, point.viscosity_pa_s)?;
        }
    }
    check_range(
        branches[0].pressure_pa,
        branches[branches.len() - 1].pressure_pa,
        min,
        max,
    )
}

// Call only on validated tables. Clamping absorbs roundoff at the endpoints.
fn interval<T>(rows: &[T], x: f64, key: impl Fn(&T) -> f64) -> (&T, &T, f64) {
    let j = rows
        .partition_point(|r| key(r) <= x)
        .clamp(1, rows.len() - 1);
    let (a, b) = (&rows[j - 1], &rows[j]);
    let t = (x - key(a)) / (key(b) - key(a));
    (a, b, t.clamp(0.0, 1.0))
}

fn mix(a: f64, b: f64, t: f64) -> f64 {
    (1.0 - t) * a + t * b
}

fn blend(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [mix(a[0], b[0], t), mix(a[1], b[1], t)]
}

fn pressure_table(points: &[Point], p: f64) -> Result<[f64; 2], String> {
    check_range(
        points[0].pressure_pa,
        points[points.len() - 1].pressure_pa,
        p,
        p,
    )?;
    let (a, b, t) = interval(points, p, |v| v.pressure_pa);
    let values = |v: &Point| reciprocal_pair(v.b, v.viscosity_pa_s);
    Ok(blend(values(a), values(b), t))
}

impl Pvt {
    pub fn validate(&self, min_pa: f64, max_pa: f64) -> Result<(), String> {
        check_interval(min_pa, max_pa)?;
        let w = &self.water;
        check_compression(w.reference_pressure_pa, w.compressibility_pa_inv, min_pa)?;
        check_pair(w.b, w.viscosity_pa_s)?;
        for p in [min_pa, max_pa] {
            let [b, m] = w.values(p);
            positive("water 1/B", b)?;
            positive("water 1/(B mu)", m)?;
        }
        match &self.oil {
            Oil::Dead { points } => check_simple(points, min_pa, max_pa),
            Oil::Live { branches } => check_live(branches, min_pa, max_pa),
        }
        .map_err(|e| format!("oil: {e}"))?;
        match &self.gas {
            Gas::Dry { points } => check_simple(points, min_pa, max_pa),
            Gas::Wet { branches } => check_wet(branches, min_pa, max_pa),
        }
        .map_err(|e| format!("gas: {e}"))?;
        self.check_split(min_pa, max_pa)
    }

    fn check_split(&self, min: f64, max: f64) -> Result<(), String> {
        let (Oil::Live { branches: oil }, Gas::Wet { branches: gas }) = (&self.oil, &self.gas)
        else {
            return Ok(());
        };
        let mut knots = vec![min, max];
        knots.extend(
            oil.iter()
                .map(bubble)
                .chain(gas.iter().map(|r| r.pressure_pa))
                .filter(|&p| min < p && p < max),
        );
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        let check = |rs: f64, rv: f64| {
            if 1.0 - rs * rv <= 1e-8 {
                return Err("saturated hydrocarbon split needs 1 - Rs Rv > 1e-8".to_owned());
            }
            Ok(())
        };
        let (mut rs, mut rv) = self.saturated(min);
        check(rs, rv)?;
        for &p in &knots[1..] {
            let (s, v) = self.saturated(p);
            check(s, v)?;
            // Piecewise linear ratios can have a quadratic product peaking
            // between table knots. Only a concave segment needs a vertex test.
            if s > rs && v < rv {
                let t = 0.5 * (rv / (rv - v) - rs / (s - rs));
                if (0.0..1.0).contains(&t) {
                    check(mix(rs, s, t), mix(rv, v, t))?;
                }
            }
            (rs, rv) = (s, v);
        }
        Ok(())
    }

    /// Saturated (Rs, Rv) at a pressure inside the validated interval.
    pub fn saturated(&self, p: f64) -> (f64, f64) {
        let rs = match &self.oil {
            Oil::Dead { .. } => 0.0,
            Oil::Live { branches } => {
                let (a, b, t) = interval(branches, p, bubble);
                mix(a.rs, b.rs, t)
            }
        };
        let rv = match &self.gas {
            Gas::Dry { .. } => 0.0,
            Gas::Wet { branches } => {
                let (a, b, t) = interval(branches, p, |r| r.pressure_pa);
                mix(a.points[0].rv, b.points[0].rv, t)
            }
        };
        (rs, rv)
    }

    /// Evaluate a validated fluid at a pressure in its validated interval.
    pub fn properties(&self, p: f64, rs: f64, rv: f64) -> Result<Properties, String> {
        positive("PVT pressure_pa", p)?;
        let (rs_sat, rv_sat) = self.saturated(p);
        for (name, x, sat) in [("Rs", rs, rs_sat), ("Rv", rv, rv_sat)] {
            if !x.is_finite() || x < 0.0 || x > sat * (1.0 + RATIO_TOL) {
                return Err(format!("{name} = {x} outside [0, {sat}] at {p} Pa"));
            }
        }
        let oil = match &self.oil {
            Oil::Dead { points } => pressure_table(points, p)?,
            Oil::Live { branches } => {
                check_range(
                    bubble(&branches[0]),
                    bubble(&branches[branches.len() - 1]),
                    p,
                    p,
                )?;
                let (a, b, t) = interval(branches, rs, |v| v.rs);
                // The ratio check above already excludes supersaturation.
                // A tiny negative overpressure can result from roundoff in pb.
                let dp = (p - mix(bubble(a), bubble(b), t)).max(0.0);
                let at = |r: &OilBranch| pressure_table(&r.points, bubble(r) + dp);
                blend(at(a)?, at(b)?, t)
            }
        };
        let gas = match &self.gas {
            Gas::Dry { points } => pressure_table(points, p)?,
            Gas::Wet { branches } => {
                check_range(
                    branches[0].pressure_pa,
                    branches[branches.len() - 1].pressure_pa,
                    p,
                    p,
                )?;
                let (a, b, t) = interval(branches, p, |v| v.pressure_pa);
                let fraction = rv / rv_sat;
                let at = |r: &GasBranch| {
                    let (lo, hi, u) = interval(&r.points, -fraction * r.points[0].rv, |v| -v.rv);
                    let values = |v: &GasPoint| reciprocal_pair(v.b, v.viscosity_pa_s);
                    blend(values(lo), values(hi), u)
                };
                blend(at(a), at(b), t)
            }
        };
        let phases = [oil, self.water.values(p), gas];
        for [b, m] in phases {
            positive("1/B", b)?;
            positive("1/(B mu)", m)?;
        }
        Ok(Properties {
            inv_b: phases.map(|v| v[0]),
            inv_b_mu: phases.map(|v| v[1]),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(x: f64, target: f64) {
        assert!(
            (x - target).abs() <= target.abs().max(1e-12) * 1e-13,
            "{x} vs {target}"
        );
    }

    fn fluid() -> Pvt {
        serde_json::from_str(
            r#"{
          "oil":{"model":"live","branches":[
            {"rs":0,"points":[
              {"pressure_pa":1e6,"b":1,"viscosity_pa_s":0.001},
              {"pressure_pa":5e6,"b":0.8,"viscosity_pa_s":0.0025}]},
            {"rs":80,"points":[
              {"pressure_pa":5e6,"b":2,"viscosity_pa_s":0.002},
              {"pressure_pa":9e6,"b":1.6,"viscosity_pa_s":0.0025}]}]},
          "gas":{"model":"wet","branches":[
            {"pressure_pa":1e6,"points":[
              {"rv":0.002,"b":0.04,"viscosity_pa_s":2e-5},
              {"rv":0,"b":0.05,"viscosity_pa_s":1e-5}]},
            {"pressure_pa":5e6,"points":[
              {"rv":0.006,"b":0.01,"viscosity_pa_s":1e-5},
              {"rv":0,"b":0.0125,"viscosity_pa_s":2e-5}]}]},
          "water":{"reference_pressure_pa":3e6,"b":1.05,"compressibility_pa_inv":5e-9,
                   "viscosity_pa_s":0.0004,"viscosibility_pa_inv":1e-9}
        }"#,
        )
        .unwrap()
    }

    #[test]
    fn live_oil_interpolates_at_constant_overpressure() {
        let f = fluid();
        f.validate(1e6, 5e6).unwrap();
        let (rs, rv) = f.saturated(3e6);
        near(rs, 40.);
        let saturated = f.properties(3e6, rs, rv).unwrap();
        near(saturated.inv_b[0], 0.75);
        near(saturated.inv_b_mu[0], 625.);
        // Rs=40, pb=3 MPa, pressure 2 MPa above bubble. Both branch midpoint
        // ordinates enter with weight 1/2. The upper one is evaluated at 7 MPa.
        let under = f.properties(5e6, rs, 0.).unwrap();
        near(under.inv_b[0], 0.84375);
        near(under.inv_b_mu[0], 500.);
    }

    #[test]
    fn wet_gas_interpolates_at_constant_fraction_of_saturation() {
        let f = fluid();
        f.validate(1e6, 5e6).unwrap();
        let (rs, rv) = f.saturated(3e6);
        near(rv, 0.004);
        let saturated = f.properties(3e6, rs, rv).unwrap();
        near(saturated.inv_b[2], 62.5);
        let half = f.properties(3e6, rs, rv / 2.).unwrap();
        near(half.inv_b[2], 56.25);
        near(half.inv_b_mu[2], 4_312_500.);
        let dry = f.properties(3e6, rs, 0.).unwrap();
        near(dry.inv_b[2], 50.);
    }

    #[test]
    fn pressure_only_tables_interpolate_reciprocal_properties() {
        let mut f = fluid();
        let points = vec![
            Point {
                pressure_pa: 1e6,
                b: 2.,
                viscosity_pa_s: 0.001,
            },
            Point {
                pressure_pa: 5e6,
                b: 1.,
                viscosity_pa_s: 0.004,
            },
        ];
        f.gas = Gas::Dry {
            points: points.clone(),
        };
        f.oil = Oil::Dead { points };
        f.validate(1e6, 5e6).unwrap();
        let props = f.properties(3e6, 0., 0.).unwrap();
        for i in [0, 2] {
            near(props.inv_b[i], 0.75);
            near(props.inv_b_mu[i], 375.);
        }
        assert_eq!(f.saturated(3e6), (0., 0.));
        assert!(f.properties(3e6, 0., 0.001).is_err());
    }

    #[test]
    fn rock_and_water_quadratic_branch_and_units() {
        let mut rock = Rock {
            reference_pressure_pa: 3e6,
            pore_volume_m3: 1000.,
            compressibility_pa_inv: 1e-8,
        };
        rock.validate(1e6, 5e6).unwrap();
        near(rock.volume(1e6), 980.2);
        near(rock.volume(3e6), 1000.);
        near(rock.volume(5e6), 1020.2);
        let q = fluid().properties(5e6, 80., 0.006).unwrap();
        near(q.inv_b[1], 1.01005 / 1.05);
        near(q.inv_b_mu[1], 1.008032 / (1.05 * 0.0004));
        rock.compressibility_pa_inv = 1e-6;
        assert!(rock.validate(1e6, 5e6).is_err());
    }

    #[test]
    fn detects_singular_split_between_safe_endpoints() {
        let mut f = fluid();
        if let Gas::Wet { branches } = &mut f.gas {
            branches[0].points[0].rv = 0.05;
            branches[1].points[0].rv = 0.005;
        }
        // Rs Rv is 0 and 0.4 at either end but 1.1 at the midpoint.
        assert!(f.validate(1e6, 5e6).unwrap_err().contains("1 - Rs Rv"));
        f.validate(1e6, 2e6).unwrap();
    }

    #[test]
    fn malformed_tables_and_bad_calibration_domains_fail() {
        let mut f = fluid();
        assert!(f.validate(9e5, 5e6).is_err());
        assert!(f.validate(1e6, 5.1e6).is_err());
        assert!(f.properties(5.1e6, 80., 0.).is_err());
        assert!(f.properties(3e6, 40. * (1. + f64::EPSILON), 0.).is_ok());
        assert!(f.properties(3e6, 41., 0.).is_err());
        assert!(f.properties(3e6, 40., 0.0041).is_err());
        assert!(f.properties(3e6, 40., f64::NAN).is_err());
        if let Oil::Live { branches } = &mut f.oil {
            branches[1].points[1].pressure_pa = 8e6;
        }
        assert!(f
            .validate(1e6, 5e6)
            .unwrap_err()
            .contains("above bubble point"));
        f.validate(1e6, 4e6).unwrap();
        if let Gas::Wet { branches } = &mut f.gas {
            branches[1].points[1].rv = 0.0001;
        }
        assert!(f.validate(1e6, 4e6).unwrap_err().contains("end at Rv"));
        let mut f = fluid();
        if let Oil::Live { branches } = &mut f.oil {
            branches[0].points.clear();
        }
        assert!(f.validate(1e6, 5e6).is_err());
    }
}
