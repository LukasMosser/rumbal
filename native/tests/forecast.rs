use darcy::deck::{read_deck, Deck};
use rumbal_darcy::{Backend, Case};
use std::path::Path;

fn fixture() -> (Case, Deck) {
    let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../bench/native/cases/vertical_flood");
    let case = serde_json::from_str(&std::fs::read_to_string(base.with_extension("json")).unwrap())
        .unwrap();
    (
        case,
        read_deck(base.with_extension("DATA").to_str().unwrap()).unwrap(),
    )
}

#[test]
fn failed_surface_match_preserves_accepted_darcy_step_and_export_history() {
    let (case, d) = fixture();
    let p = &case.schedule[0];
    let mut sim = case.start(&d, Backend::Cpu).unwrap();
    let first = sim.advance(p).unwrap();
    let mut retry = fixture().0.schedule.remove(0);
    retry.separator_pressure_pa = case.fluid.max_pressure_pa;
    assert!(sim.advance(&retry).is_err());
    assert_eq!(sim.current().report.day, 0.5);
    assert_eq!(sim.exported_sm3(), first.exported_sm3);
    let next = sim.advance(p).unwrap();
    let uninterrupted = case.run(&d, Backend::Cpu).unwrap();
    assert_eq!(next.injected_sm3, uninterrupted.states[1].injected_sm3);
    assert_eq!(next.exported_sm3, uninterrupted.states[1].exported_sm3);
    assert_eq!(next.bhp_pa, uninterrupted.states[1].bhp_pa);
    assert_eq!(next.trials, uninterrupted.states[1].trials);
}

#[test]
fn mismatched_reference_conditions_changes_of_layout_and_bad_probes_fail() {
    let (mut case, mut d) = fixture();
    let saved = case.fluid.density_kg_m3;
    case.fluid.density_kg_m3.water *= 1.01;
    assert!(case.validate(&d).is_err());
    case.fluid.density_kg_m3 = saved;
    case.blocks.push(1);
    assert!(case.validate(&d).is_err());
    case.blocks.pop();
    d.controls.insert(1, d.wells.clone());
    assert!(case.validate(&d).is_err());
}

#[cfg(not(feature = "cuda"))]
#[test]
fn no_implicit_fallback_when_requesting_cuda() {
    let (case, d) = fixture();
    assert!(case.run(&d, Backend::Cuda).unwrap_err().contains("CUDA"));
}
