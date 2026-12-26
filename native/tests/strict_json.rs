use std::{
    io::Write,
    process::{Command, Stdio},
};

#[test]
fn reject_duplicate_member_before_reading_the_deck() {
    let input = include_str!("../../bench/native/cases/vertical_flood.json").replacen(
        r#""duration_s":"#,
        r#""duration_s":1,"duration_\u0073":"#,
        1,
    );
    let expected = serde_json::from_str::<rumbal_darcy::Case>(&input)
        .unwrap_err()
        .to_string();
    assert!(expected.contains("duplicate field `duration_s`"));
    for action in ["validate", "run"] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_rumbal-darcy"))
            .args([action, "-", "absent.DATA"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(input.as_bytes())
            .unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.stdout.is_empty());
        assert_eq!(output.status.code(), Some(2));
        let diagnostic: serde_json::Value = serde_json::from_slice(&output.stderr).unwrap();
        assert_eq!(diagnostic["error"], expected);
    }
}
