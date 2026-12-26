//! Check the original JSON bytes. Converting to Value first would discard
//! the earlier occurrence of each repeated member.
use rumbal::{history::HistoryMatch, Case};
use serde_json::Value;
use std::{
    io::Write,
    process::{Command, Stdio},
};

fn error(action: &str, input: &str) -> String {
    let mut child = Command::new(env!("CARGO_BIN_EXE_rumbal"))
        .args([action, "-"])
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    let result = child.wait_with_output().unwrap();
    assert_eq!(result.status.code(), Some(2));
    assert!(result.stdout.is_empty());
    let report = serde_json::from_slice::<Value>(&result.stderr).unwrap();
    report["error"].as_str().unwrap().to_owned()
}

#[test]
fn duplicate_history_model_member_is_rejected_by_rust_and_both_commands() {
    let input = r#"{
        "kind":"history_match", "schema_version":1,
        "model":{"kind":"gas","schema_version":1,
                 "initial_pressure_pa":1,"initial_pressure_\u0070a":19000000,
                 "initial_gas_sm3":85000000,"z":{"model":"ideal"},
                 "cumulative_production_sm3":[0,10000000]},
        "parameters":[{"path":"/initial_pressure_pa","lower":15000000,"upper":25000000}],
        "observations":[{"path":"/rows/0/pressure_pa","measured":20000000,"sigma":100000}]
    }"#;
    let expected = "duplicate JSON member 'initial_pressure_pa'";
    let model = input.replace(r#""kind":"history_match","#, "");
    for issue in [
        serde_json::from_str::<HistoryMatch>(&model)
            .unwrap_err()
            .to_string(),
        serde_json::from_str::<Case>(input).unwrap_err().to_string(),
        error("validate", input),
        error("run", input),
    ] {
        assert!(issue.contains(expected), "{issue}");
    }
}

#[test]
fn specialized_duplicate_feed_error_is_preserved() {
    let input = include_str!("../examples/gathering.json").replacen(
        r#""W1": {"oil":"#,
        r#""W1":{"oil":0,"water":0,"gas":0},"W1":{"oil":"#,
        1,
    );
    let reason = error("validate", &input);
    assert!(reason.contains("duplicate feed 'W1'"), "{reason}");
}
