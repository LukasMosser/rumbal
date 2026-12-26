use rumbal_darcy::{Backend, Case};
use serde_json::json;
use std::{
    env, fs,
    io::{self, Read},
    process::ExitCode,
};
const HELP: &str = "rumbal-darcy <validate|run> <CASE.json|-> <DECK.DATA> [--backend cpu|cuda]";
fn execute() -> Result<(), String> {
    let mut args = env::args().skip(1);
    let command = args.next().unwrap_or_else(|| "--help".into());
    if command == "--version" || command == "-V" {
        if args.next().is_some() {
            return Err(HELP.into());
        }
        println!("rumbal-darcy {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if command == "--help" || command == "-h" {
        println!("{HELP}");
        return Ok(());
    }
    let input = args.next().ok_or(HELP)?;
    let path = args.next().ok_or(HELP)?;
    let backend = match args.next().as_deref() {
        None => Backend::Cpu,
        Some("--backend") => match args.next().as_deref() {
            Some("cpu") => Backend::Cpu,
            Some("cuda") => Backend::Cuda,
            _ => return Err(HELP.into()),
        },
        _ => return Err(HELP.into()),
    };
    if args.next().is_some() || !matches!(command.as_str(), "validate" | "run") {
        return Err(HELP.into());
    }
    let mut text = String::new();
    if input == "-" {
        io::stdin()
            .read_to_string(&mut text)
            .map_err(|e| e.to_string())?;
    } else {
        text = fs::read_to_string(input).map_err(|e| e.to_string())?;
    }
    let model: Case =
        rumbal::strict_json::from_slice(text.as_bytes()).map_err(|e| e.to_string())?;
    let d = darcy::deck::read_deck(&path)?;
    let answer = if command == "run" {
        serde_json::to_string(&model.run(&d, backend)?).map_err(|e| e.to_string())?
    } else {
        model.start(&d, backend)?;
        json!({"kind":model.kind,"valid":true,"schema_version":1,"engine_version":env!("CARGO_PKG_VERSION"),"backend":backend}).to_string()
    };
    println!("{answer}");
    Ok(())
}
fn main() -> ExitCode {
    match execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{}", json!({"error":error}));
            ExitCode::from(2)
        }
    }
}
