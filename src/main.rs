use rumbal::{Case, Report, SCHEMA_VERSION};
use serde::Serialize;
use std::{
    env, fs,
    io::{self, Read, Write},
    process::ExitCode,
};

const HELP: &str = "rumbal — material balance and production modeling

Usage: rumbal <validate|run> [CASE.json|-]
       rumbal --version

Read one JSON case from a file or standard input (default).
Write one JSON result to stdout, or a JSON error to stderr and exit 2.
Examples and input units are in the repository's examples/ and docs/.";

#[derive(Serialize)]
struct Envelope {
    schema_version: u32,
    engine_version: &'static str,
    #[serde(flatten)]
    report: Report,
}

fn execute() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let command = args.next().unwrap_or_else(|| "--help".into());
    let version = env!("CARGO_PKG_VERSION");
    match command.as_str() {
        "-h" | "--help" => return writeln!(io::stdout(), "{HELP}").map_err(|e| e.to_string()),
        "-V" | "--version" => {
            return writeln!(io::stdout(), "rumbal {version}").map_err(|e| e.to_string())
        }
        "validate" | "run" => {}
        _ => return Err("expected validate or run (see --help)".into()),
    }

    let path = args.next().unwrap_or_else(|| "-".into());
    if args.next().is_some() {
        return Err("expected exactly one input file or -".into());
    }
    let bytes = if path == "-" {
        let mut buf = Vec::new();
        io::stdin()
            .read_to_end(&mut buf)
            .map_err(|e| e.to_string())?;
        buf
    } else {
        fs::read(&path).map_err(|e| format!("{path}: {e}"))?
    };
    let case: Case =
        rumbal::strict_json::from_slice(&bytes).map_err(|e| format!("invalid case: {e}"))?;
    let mut output = if command == "validate" {
        case.validate()?;
        serde_json::to_vec_pretty(&serde_json::json!({
            "schema_version": SCHEMA_VERSION, "engine_version":version, "valid": true
        }))
    } else {
        serde_json::to_vec_pretty(&Envelope {
            schema_version: SCHEMA_VERSION,
            engine_version: version,
            report: case.run()?,
        })
    }
    .map_err(|e| e.to_string())?;
    output.push(b'\n');
    io::stdout().write_all(&output).map_err(|e| e.to_string())
}

fn main() -> ExitCode {
    match execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{}", serde_json::json!({"error": message}));
            ExitCode::from(2)
        }
    }
}
