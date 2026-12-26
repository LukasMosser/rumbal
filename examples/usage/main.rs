use rumbal::{Case, Report};

fn main() -> Result<(), String> {
    let input = std::fs::read_to_string("examples/production.json").map_err(|e| e.to_string())?;
    let case: Case = serde_json::from_str(&input).map_err(|e| e.to_string())?;
    case.validate()?;
    let Report::Production(report) = case.run()? else {
        return Err("Expected a production case".into());
    };
    for s in report.states {
        println!(
            "Day {:.0}   cumulative oil {:.2} Sm³",
            s.time_s / 86_400.,
            s.exported_sm3.oil
        );
    }
    Ok(())
}
