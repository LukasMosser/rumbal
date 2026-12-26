"""Build a self-contained Rumbal/Darcy comparison from the connected-case CSVs."""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_REPORT = HERE.parents[1] / "target" / "connected-comparison.html"
SOURCES = [
    ("timesteps.csv", "tank", "cell_steps"),
    ("connections.csv", "connection", "connection_steps"),
    ("field.csv", "field", "steps"),
]


def subject(scope, row):
    if scope == "tank":
        return row["tank"] + (" · Aquifer" if row["aquifer"].lower() == "true" else "")
    if scope == "connection":
        return f'{row["from"]} → {row["to"]}'
    return "Field total"


def load(directory):
    summary = json.loads((directory / "summary.json").read_text())
    groups = {name: {} for name in summary["cases"]}
    for file, scope, _ in SOURCES:
        with (directory / file).open(newline="") as stream:
            reader = csv.DictReader(stream)
            fields = reader.fieldnames or []
            metrics = [key.removeprefix("rumbal_") for key in fields if key.startswith("rumbal_")]
            if not metrics or any("darcy_" + key not in fields for key in metrics):
                raise ValueError(f"missing paired series in {file}")
            for row in reader:
                name, label = row["case"], subject(scope, row)
                history = groups[name].setdefault((scope, label), [])
                if int(row["step"]) != len(history) + 1:
                    raise ValueError(f"missing or unordered step for {name} / {label}")
                sample = dict(time=float(row["time_s"]), failures=row["failures"])
                if scope == "tank":
                    sample.update(phase=row["phase"], control=row["active_control"])
                for key in metrics:
                    values = [row[solver + key] for solver in ("rumbal_", "darcy_")]
                    if key != "bhp_pa" or any(values):
                        sample[key] = list(map(float, values))
                history.append(sample)

    cases = {}
    for name, subjects in groups.items():
        stats = summary["cases"][name]
        days = [row["time"] / 86400 for row in subjects.get(("field", "Field total"), [])]
        if not days or any(a >= b for a, b in zip([0] + days, days)):
            raise ValueError(f"invalid time axis for {name}")
        series = []
        failures = set()
        for (scope, label), history in subjects.items():
            if days != [row.pop("time") / 86400 for row in history]:
                raise ValueError(f"misaligned time axis for {name} / {label}")
            failures.update(i for i, row in enumerate(history) if row["failures"])
            series.append(dict(scope=scope, label=label, rows=history))
        for _, scope, count in SOURCES:
            if stats[count] != sum(len(s["rows"]) for s in series if s["scope"] == scope):
                raise ValueError(f"inconsistent {scope} count for {name}")
        if len(failures) != stats["failed_steps"]:
            raise ValueError(f"inconsistent failures for {name}")
        cases[name] = dict(days=days, series=series)
    for count in ("steps", "cell_steps", "connection_steps", "failed_steps"):
        if summary[count] != sum(s[count] for s in summary["cases"].values()):
            raise ValueError(f"inconsistent total for {count}")
    return dict(summary=summary, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    data = json.dumps(load(args.results), separators=(",", ":"), allow_nan=False, ensure_ascii=False)
    template = (HERE / "report.html.in").read_text(encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(template.replace("@@DATA@@", data.replace("<", r"\u003c")), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
