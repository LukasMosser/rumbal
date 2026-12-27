"""Build the standalone Rumbal cases, daily audit tables and offline Volve report."""

import argparse
import csv
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "python"))

from . import field, reference, wells, workbook


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def render(field_rows, series, totals, failures):
    columns = ("date", "observed_bar", "wellhead_bar", "holdout", "tubing_bar",
               "drawdown_bar", "lift_bar", "liquid_sm3_day", "water_cut",
               "oil_sm3_day", "water_sm3_day", "gas_sm3_day")
    compact = {well: [{k: r[k] for k in columns} for r in seq] for well, seq in series.items()}
    data = dict(field=field_rows, wells=compact, totals=totals, failed=len(failures))
    encoded = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    return (HERE / "report.html").read_text(encoding="utf-8").replace("__VOLVE_DATA__", encoded)


def build(xlsx, archive, output, binary, download=False):
    rows, source = workbook.load(xlsx, download=download)
    pvt, history = reference.load(archive, download=download)
    models, trajectory, field_rows, audit = field.simulate(rows, pvt, history, binary)
    series, gauges, examples = wells.evaluate(rows, trajectory, pvt, binary)
    summary = dict(workbook=source, simulation=dict(url=reference.URL, sha256=reference.SHA256),
                   field=audit, wells=gauges)
    output.mkdir(parents=True, exist_ok=True)
    for name, model in models.items():
        save_json(output / f"tank-{name}.json", model)
    for well, (stamp, case) in examples.items():
        save_json(output / f"lift-{well.removeprefix('15/9-')}-{stamp}.json", case)
    save_json(output / "summary.json", summary)
    save_csv(output / "field.csv", field_rows)
    save_csv(output / "days.csv", trajectory)
    save_csv(output / "pressure.csv", [r for seq in series.values() for r in seq])
    save_csv(output / "allocations.csv", [
        dict(date=r.date, well=r.well, role="production" if r.producer else "injection",
             hours=r.hours, oil_sm3=r.oil, water_sm3=r.water, gas_sm3=r.gas,
             injection_sm3=r.injection, downhole_bar=r.dhp, wellhead_bar=r.whp,
             pressure_screen=wells.screen(r)) for r in rows])
    page = render(field_rows, series, audit["totals"], gauges["failed_traverses"])
    (output / "index.html").write_text(page, encoding="utf-8")
    notes = (HERE / "README.md").read_text(encoding="utf-8")
    (output / "README.md").write_text(notes.replace("[Volve in four compartments](connected.md)",
        "Volve in four compartments (`bench/volve/connected.md` in the checkout)"), encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Fetch missing pinned public inputs")
    parser.add_argument("--xlsx", type=Path, default=ROOT / "target/volve/production.xlsx")
    parser.add_argument("--archive", type=Path, default=ROOT / "target/volve/2016.zip")
    parser.add_argument("--output", type=Path, default=ROOT / "target/volve/results")
    exe = "rumbal.exe" if os.name == "nt" else "rumbal"
    parser.add_argument("--binary", default=os.environ.get("RUMBAL_BIN", ROOT / "target/release" / exe))
    args = parser.parse_args()
    summary = build(**vars(args))
    print(f"{summary['field']['days']} daily steps. Field MAE vs simulated PAV in bar")
    for key in ("tank_bar", "adjusted_bar", "matched_bar"):
        print(key, round(summary["field"][key]["mae_bar"], 3))
    print("Held-out well MAE in bar")
    for model, score in summary["wells"]["holdout"].items():
        print(model, round(score["mae_bar"], 3), "on", score["n"], "well-days")
    print("Failed traverses", len(summary["wells"]["failed_traverses"]))
    print(args.output / "index.html")


if __name__ == "__main__":
    main()
