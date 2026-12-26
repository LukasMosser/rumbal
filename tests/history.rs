use rumbal::history::{HistoryMatch, Prior};
use serde_json::{json, Value};

fn sample() -> HistoryMatch {
    let mut v: Value =
        serde_json::from_str(include_str!("../examples/history_match.json")).unwrap();
    v.as_object_mut().unwrap().remove("kind");
    serde_json::from_value(v).unwrap()
}

#[test]
fn gas_line_and_forecast_variance_have_independent_solutions() {
    let m = sample();
    let report = m.run().unwrap();
    assert!(report.converged && report.active_bounds.is_empty());
    assert_eq!(report.data_rank, 2);
    assert!((report.fitted_model["initial_gas_sm3"].as_f64().unwrap() - 1e8).abs() < 0.01);
    assert!((report.fitted_model["initial_pressure_pa"].as_f64().unwrap() - 2e7).abs() < 0.01);
    assert!(report.data_chi_square < 1e-12);
    assert!((report.holdout_chi_square - 4.).abs() < 1e-6);
    let f = &report.forecasts[0];
    assert!((f.predicted - 6e6).abs() < 0.01);
    // The ideal-gas model is a straight line against withdrawal. The fitted
    // line has variance sigma^2 (1/n + (x-xbar)^2 / sum((xi-xbar)^2)).
    let mean = 35. / 3.;
    let ss: f64 = [0., 10., 25.].iter().map(|x| f64::powi(x - mean, 2)).sum();
    let expected = 1e5 * (1. / 3. + (70. - mean).powi(2) / ss).sqrt();
    assert!((f.standard_error.unwrap() - expected).abs() < 0.01);
    assert_eq!(m.model["initial_gas_sm3"], 85000000);
}

#[test]
fn rank_deficiency_and_prior_information_stay_distinct() {
    let mut m = sample();
    m.observations.truncate(1);
    let fit = m.run().unwrap();
    assert_eq!(fit.data_rank, 1);
    assert!(fit.covariance.is_none() && fit.forecasts[0].standard_error.is_none());
    m.parameters[1].prior = Some(Prior {
        mean: 95e6,
        sigma: 2e6,
    });
    let fit = m.run().unwrap();
    assert!(fit.converged);
    assert_eq!(fit.data_rank, 1);
    assert!((fit.fitted_model["initial_gas_sm3"].as_f64().unwrap() - 95e6).abs() < 0.01);
    assert!((fit.covariance.unwrap()[1][1] / 4e12 - 1.).abs() < 1e-7);
}

#[test]
fn fit_does_not_use_held_out_measurements() {
    let mut m = sample();
    let fit = m.run().unwrap();
    m.observations.last_mut().unwrap().measured = 5e6;
    let changed = m.run().unwrap();
    assert_eq!(fit.fitted_model, changed.fitted_model);
    assert_eq!(fit.covariance, changed.covariance);
    assert!(changed.holdout_chi_square > 2000.);
}

#[test]
fn bound_limited_and_truncated_fits_suppress_intervals() {
    let mut m = sample();
    m.parameters[1].upper = 90e6;
    let report = m.run().unwrap();
    assert!(report.converged);
    assert_eq!(report.active_bounds, vec!["/initial_gas_sm3"]);
    assert!(report.covariance.is_none());
    let mut m = sample();
    m.max_iterations = 1;
    let report = m.run().unwrap();
    assert!(!report.converged);
    assert!(report.data_chi_square < report.initial_chi_square);
    assert!(report.covariance.is_none());
}

#[test]
fn malformed_inputs_fail_even_on_validation() {
    let m = sample();
    for (path, value) in [
        ("/model/kind", json!("history_match")),
        ("/model/kind", json!("optimize")),
        ("/parameters/1/path", json!("/initial_pressure_pa")),
        ("/parameters/0/path", json!("/z")),
        ("/observations/0/path", json!("/rows/12/pressure_pa")),
        ("/observations/0/sigma", json!(0)),
        ("/parameters/0/lower", json!(21e6)),
        ("/max_iterations", json!(0)),
        ("/observations", json!([])),
    ] {
        let mut case = serde_json::to_value(&m).unwrap();
        *case.pointer_mut(path).unwrap() = value;
        let case: HistoryMatch = serde_json::from_value(case).unwrap();
        assert!(case.validate().is_err(), "{path}");
        assert!(case.run().is_err(), "{path}");
    }
}

#[test]
fn precise_pressure_reference_does_not_mask_a_volume_direction() {
    let mut m = sample();
    m.observations[0].sigma = 0.1;
    let fit = m.run().unwrap();
    assert!(fit.converged);
    assert_eq!(fit.data_rank, 2);
    assert!(fit.covariance.is_some());
    assert!((fit.fitted_model["initial_gas_sm3"].as_f64().unwrap() - 1e8).abs() < 0.1);
}

#[test]
fn overflow_cannot_turn_into_a_convergence_claim() {
    let mut m = sample();
    m.parameters.truncate(1);
    m.observations.truncate(2);
    for o in &mut m.observations {
        o.path = "/rows/0/pressure_pa".into();
        o.measured = 2e7;
        o.sigma = 1e-147;
    }
    assert!(m.run().is_err());
}
