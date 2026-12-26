"""Render the saved timestep comparisons as one offline HTML file."""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_REPORT = HERE.parents[1] / "target" / "tank-comparison.html"


def load(directory):
    summary = json.loads((directory / "summary.json").read_text())
    cases = {name: [] for name in summary["cases"]}
    with (directory / "timesteps.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            name = row.pop("case")
            step = int(row.pop("step"))
            if step != len(cases[name]) + 1:
                raise ValueError(f"missing or unordered steps for {name}")
            values = {k: float(v) if v else None for k, v in row.items()
                      if k.startswith(("rumbal_", "darcy_"))}
            cases[name].append(dict(step=step, day=float(row["time_s"]) / 86400,
                                    phase=row["phase"], failures=row["failures"], **values))
    if not cases or summary["steps"] != sum(map(len, cases.values())):
        raise ValueError("timestep count does not match the summary")
    for name, rows in cases.items():
        stats = summary["cases"][name]
        if (not rows or len(rows) != stats["steps"]
                or sum(bool(row["failures"]) for row in rows) != stats["failed_steps"]):
            raise ValueError(f"timestep results do not match the summary for {name}")
    return dict(summary=summary, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    data = json.dumps(load(args.results), separators=(",", ":"), allow_nan=False)
    template = (HERE / "report.html.in").read_text(encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(template.replace("@@DATA@@", data.replace("<", r"\u003c")), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
