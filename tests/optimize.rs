//! Exercise finite control search, input bounds and per-step operating limits.
use rumbal::{
    optimizer::{Limits, Objective, Optimize, Outcome, Status},
    tank::Components,
    Case,
};

fn example() -> Optimize {
    let Case::Optimize(case) =
        serde_json::from_str(include_str!("../examples/optimize.json")).unwrap()
    else {
        panic!()
    };
    *case
}

fn small() -> Optimize {
    let mut case = example();
    case.decisions.truncate(1);
    case.decisions[0].periods = vec![1];
    case.decisions[0].choices.truncate(2);
    case.production.schedule.truncate(1);
    case.production.schedule[0].steps = 1;
    case.limits = Limits::default();
    case
}

#[test]
fn preserve_linked_choices_and_early_capacity_violations_in_one_scenario() {
    let case = example();
    let report = case.run().unwrap();
    assert_eq!(report.outcome, Outcome::Optimal);
    assert_eq!(
        (report.feasible, report.infeasible, report.failed),
        (4, 2, 0)
    );
    assert_eq!(report.best_index, Some(2));
    let schedule = report.best_schedule.unwrap();
    assert_eq!(schedule[0].separator_pressure_pa, 5e6);
    assert_eq!(schedule[2].separator_pressure_pa, 5e6);
    let candidate = &report.candidates[0];
    assert!(candidate.score.is_none());
    assert_eq!(candidate.scenarios[0].status, Status::Feasible);
    let high = &candidate.scenarios[1];
    assert_eq!(high.status, Status::Infeasible);
    assert_eq!(high.steps[0].violations[0].constraint, "max_liquid_sm3_s");
    assert!(high.steps[1..].iter().all(|s| s.violations.is_empty()));
    let injection = &report.candidates[3].scenarios[0];
    assert_eq!(injection.steps[2].export_sm3_s, Components::default());
    assert!((injection.steps[2].net_cash + 8.64 * 8.0).abs() < 1e-10);
    assert_eq!(injection.injected_sm3.water, 8.64);
    assert_eq!(case.production.schedule[0].separator_pressure_pa, 5e6);
}

#[test]
fn maximization_handles_negative_scores_and_stable_ties() {
    let mut c = small();
    c.scenarios[1].netback_per_sm3 = Some(Components {
        oil: -100.0,
        ..Components::default()
    });
    let mean = c.run().unwrap();
    assert_eq!(mean.best_index, Some(0));
    c.objective = Objective::WorstNpv;
    let worst = c.run().unwrap();
    assert_eq!(worst.best_index, Some(1));
    assert!(worst.candidates.iter().all(|x| x.score.unwrap() < 0.0));
    c.economics.netback_per_sm3 = Components::default();
    c.scenarios[1].netback_per_sm3 = None;
    assert_eq!(c.run().unwrap().best_index, Some(0));
}

#[test]
fn infeasibility_and_failed_hydraulics_have_distinct_outcomes() {
    let mut c = small();
    c.scenarios.truncate(1);
    c.limits.max_liquid_sm3_s = Some(0.0);
    let infeasible = c.run().unwrap();
    assert_eq!(infeasible.outcome, Outcome::Infeasible);
    assert!(infeasible.best_index.is_none() && infeasible.best_schedule.is_none());
    assert_eq!(infeasible.infeasible, 2);
    c.limits = Limits::default();
    // This valid separator boundary leaves insufficient pressure room for the tubing.
    c.decisions[0].choices[0].separator_pressure_pa = Some(30e6);
    let partial = c.run().unwrap();
    assert_eq!(partial.outcome, Outcome::Incomplete);
    assert_eq!(partial.best_index, Some(1));
    let failed = &partial.candidates[0];
    assert_eq!(failed.status, Status::Failed);
    assert!(failed.expected_npv.is_none() && failed.score.is_none());
    assert!(failed.scenarios[0]
        .failure
        .as_ref()
        .unwrap()
        .contains("period 1, step 1"));
    assert_eq!(
        partial.candidates[1].expected_npv,
        infeasible.candidates[1].expected_npv
    );
}

#[test]
fn enforce_field_and_local_constraints_with_distinct_units() {
    let mut c = example();
    c.scenarios.truncate(1);
    c.decisions[0].choices.truncate(1);
    c.limits = Limits {
        min_flowing_bhp_pa: Some(25e6),
        max_tank_pressure_pa: Some(15e6),
        max_separator_change_pa: Some(1e6),
        min_oil_sm3_s: Some(1e-9),
        max_water_cut: Some(0.0),
        max_water_sm3_s: Some(0.0),
        max_injection_sm3_s: Some(Components::default()),
        ..Limits::default()
    };
    let report = c.run().unwrap();
    let steps = &report.candidates[1].scenarios[0].steps;
    let has = |i: usize, key, location| {
        steps[i]
            .violations
            .iter()
            .any(|v| v.constraint == key && v.location == location)
    };
    assert!(has(0, "min_flowing_bhp_pa", "P1"));
    assert!(has(0, "max_tank_pressure_pa", "T1"));
    assert!(has(0, "max_water_cut", "field"));
    assert!(has(0, "max_water_sm3_s", "field"));
    assert!(has(2, "max_injection_sm3_s", "water"));
    assert!(has(2, "min_oil_sm3_s", "field"));
    assert!(!has(2, "min_flowing_bhp_pa", "P1"));
    assert!(!has(2, "max_water_cut", "field"));
    assert!(!has(1, "max_separator_change_pa", "separator"));
    assert!(
        has(2, "max_separator_change_pa", "separator")
            && has(3, "max_separator_change_pa", "separator")
    );
}

#[test]
fn live_gas_sales_count_component_in_liquid_and_separator_gas_is_local() {
    let mut c = small();
    let Case::Production(mut m) =
        serde_json::from_str(include_str!("../examples/production.json")).unwrap()
    else {
        panic!()
    };
    m.schedule.truncate(1);
    m.schedule[0].steps = 1;
    m.schedule[0].duration_s = 86400.0;
    c.production = m;
    c.scenarios.truncate(1);
    c.decisions[0].choices.truncate(1);
    c.limits.max_gas_sm3_s = Some(0.0);
    c.limits.max_separator_gas_m3_s = Some(0.0);
    c.economics.netback_per_sm3 = Components {
        gas: 1.0,
        ..Components::default()
    };
    c.economics.discount_rate_year_inv = 0.0;
    let report = c.run().unwrap();
    let f = &report.candidates[0].scenarios[0];
    let step = &f.steps[0];
    assert_eq!(f.npv.unwrap(), f.exported_sm3.gas);
    let find = |key| {
        step.violations
            .iter()
            .find(|v| v.constraint == key)
            .unwrap()
            .value
    };
    let standard = find("max_gas_sm3_s");
    assert_eq!(standard, step.export_sm3_s.gas);
    assert!(standard > find("max_separator_gas_m3_s"));
}

#[test]
fn validate_all_alternatives_and_cap_products_before_simulating() {
    let mut c = small();
    c.decisions[0].choices[1].shut_wells = Some(vec!["unknown".into()]);
    assert!(c.validate().unwrap_err().contains("unknown shut well"));
    let mut c = example();
    c.decisions[1].periods = vec![1];
    c.validate().unwrap(); // distinct fields in the same period
    c.decisions[1].choices[0].separator_pressure_pa = Some(3e6);
    assert!(c.validate().unwrap_err().contains("overlapping"));
    let mut c = small();
    c.scenarios[0].weight = 0.0;
    assert!(c.validate().is_err());
    let mut c = small();
    c.decisions[0].periods = vec![0];
    assert!(c.validate().is_err());
    let mut c = small();
    c.production.schedule[0].steps = 30_000;
    assert!(c.run().unwrap_err().contains("100000"));
    let mut c = small();
    c.decisions[0]
        .choices
        .resize(4097, small().decisions[0].choices[0].clone());
    assert!(c.validate().unwrap_err().contains("4096"));
}

#[test]
fn lost_discount_factor_cannot_create_false_zero_value() {
    let mut c = small();
    c.economics.discount_rate_year_inv = f64::MAX;
    let report = c.run().unwrap();
    assert_eq!(report.outcome, Outcome::Incomplete);
    assert!(report.best_index.is_none());
    assert!(report.candidates[0].scenarios[0]
        .failure
        .as_ref()
        .unwrap()
        .contains("underflow"));
}

#[test]
fn opposing_large_netbacks_cannot_hide_the_deciding_scenario() {
    let mut c = small();
    c.decisions[0].choices[0].separator_pressure_pa = Some(7e6);
    c.decisions[0].choices[1].separator_pressure_pa = Some(3e6);
    c.economics.discount_rate_year_inv = 0.0;
    c.scenarios = [1e18, 1.0, -1e18]
        .into_iter()
        .enumerate()
        .map(|(i, oil)| rumbal::optimizer::Scenario {
            id: i.to_string(),
            weight: 1.0,
            well_connection_factors: Default::default(),
            netback_per_sm3: Some(Components {
                oil,
                ..Components::default()
            }),
        })
        .collect();
    for _ in 0..3 {
        let report = c.run().unwrap();
        assert_eq!(report.best_index, Some(1));
        for candidate in report.candidates {
            let expected = candidate.scenarios[0].exported_sm3.oil / 3.0;
            assert!((candidate.expected_npv.unwrap() - expected).abs() < 1e-12);
        }
        c.scenarios.rotate_left(1);
    }
}
