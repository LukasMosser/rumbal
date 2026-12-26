"""Build a self-contained Rumbal/Darcy production comparison from verified CSVs."""
import argparse
import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_REPORT = HERE.parents[1] / "target" / "production-comparison.html"
SUBJECTS = {
    "field.csv": ("field", ()),
    "wells.csv": ("well", ("well",)),
    "tanks.csv": ("tank", ("tank",)),
    "links.csv": ("link", ("from", "to")),
    "ports.csv": ("port", ("port",)),
}


def number(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError(f"nonfinite comparison value {value!r}")
    return x


def read_summary(path):
    summary = json.loads(path.read_text(encoding="utf-8"))
    limits = summary["limits"]
    if not limits or any(number(tol) < 0 for tol in limits.values()):
        raise ValueError("expected nonnegative limits")
    cases = {}
    for item in summary["cases"]:
        name, maxima, count = item["case"], item["maxima"], item["steps"]
        if not name or name in cases or not isinstance(count, int) or count <= 0:
            raise ValueError(f"invalid case or step count for {name!r}")
        if maxima.keys() != limits.keys() or any(number(v) < 0 for v in maxima.values()):
            raise ValueError(f"incomplete or invalid maxima for {name}")
        passed = all(v <= limits[k] for k, v in maxima.items())
        if item["passed"] is not passed:
            raise ValueError(f"inconsistent pass status for {name}")
        cases[name] = dict(item, times=[], durations=[], separator=[], subjects={}, failures=[])
    if not cases or summary["passed"] is not all(c["passed"] for c in cases.values()):
        raise ValueError("inconsistent production summary")
    if summary["maxima"] != {k: max(c["maxima"][k] for c in cases.values()) for k in limits}:
        raise ValueError("inconsistent overall maxima")
    return cases, summary


def read_series(path, cases, scope, columns, expected):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames or []
        keys = [k.removeprefix("rumbal_") for k in names if k.startswith("rumbal_")]
        darcy = {k.removeprefix("darcy_") for k in names if k.startswith("darcy_")}
        if not keys or set(keys) != darcy or len(names) != len(set(names)):
            raise ValueError(f"expected unique paired series in {path.name}")
        count = 0
        for row in reader:
            count += 1
            name, step = row["case"], int(row["step"])
            location = tuple(row[k] for k in columns)
            if name not in cases or not all(location):
                raise ValueError(f"unknown case or missing ID in {path.name}, row {reader.line_num}")
            case = cases[name]
            label = " → ".join(location) if location else "Field"
            subject = case["subjects"].setdefault(
                (scope, location), dict(scope=scope, label=label, rows=[]))
            context = f"{name} / {label} / step {step}"
            if step != len(subject["rows"]) + 1 or step > case["steps"]:
                raise ValueError(f"missing, duplicate or unordered row at {context}")
            if row["failures"]:
                case["failures"].append(dict(step=step, label=label, keys=row["failures"].split()))
            t, dt = number(row["time_s"]), number(row["dt_s"])
            if scope == "field":
                previous = case["times"][-1] if step > 1 else 0.0
                if not (t > previous and dt > 0 and math.isclose(previous + dt, t)):
                    raise ValueError(f"inconsistent elapsed time at {context}")
                case["times"].append(t)
                case["durations"].append(dt)
                case["separator"].append(number(row["separator_pressure_pa"]))
            elif step > len(case["times"]) or (t, dt) != (
                    case["times"][step-1], case["durations"][step-1]):
                raise ValueError(f"misaligned elapsed time at {context}")
            values = {}
            for key in keys:
                pair = [row["rumbal_" + key], row["darcy_" + key]]
                if key.endswith("_gas_holdup") and pair == ["", ""]:
                    values[key] = None
                else:
                    values[key] = list(map(number, pair))
            subject["rows"].append(values)
        if count != expected:
            raise ValueError(f"inconsistent row count in {path.name}")


def load(directory):
    cases, summary = read_summary(directory / "summary.json")
    # Read the field first so every other stream can verify its time axis.
    for file, (scope, columns) in SUBJECTS.items():
        read_series(directory / file, cases, scope, columns, summary["rows"][Path(file).stem])
    for name, case in cases.items():
        series = list(case["subjects"].values())
        if {s["scope"] for s in series} != {s for s, _ in SUBJECTS.values()}:
            raise ValueError(f"missing comparison scope for {name}")
        if {s["label"] for s in series if s["scope"] == "port"} != {"oil", "water", "gas"}:
            raise ValueError(f"incomplete separator for {name}")
        failures = {k for item in case["failures"] for k in item["keys"]}
        if failures != {k for k, v in case["maxima"].items() if v > summary["limits"][k]}:
            raise ValueError(f"inconsistent failures for {name}")
        for s in series:
            if len(s["rows"]) != case["steps"]:
                raise ValueError(f"incomplete history for {name} / {s['label']}")
        case["subjects"] = series
    return dict(summary, cases=list(cases.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    data = json.dumps(load(args.results), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    template = (HERE / "report.html.in").read_text(encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(template.replace("@@DATA@@", data.replace("<", r"\u003c")), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
