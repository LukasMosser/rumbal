"""Build a self-contained comparison of tank, Darcy CPU and recorded CUDA checks."""
import argparse
import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
DEFAULT_REPORT = HERE.parents[1] / "target/native-comparison.html"
COMPONENTS = ("oil", "water", "gas")
FLOW = [f"{c}_{u}" for c in COMPONENTS for u in ("sm3_s", "sm3")]
PAIRED = {
    "wells": ["bhp_pa", *FLOW],
    "completions": ["head_pa", *FLOW],
    "blocks": ["pressure_pa", "so", "sw", "sg", "rs", "rv", *(f"{c}_sm3" for c in COMPONENTS)],
    "steps": [f"{c}_{k}_sm3" for c in COMPONENTS for k in ("produced", "injected", "exported", "inventory")],
}
MEASURED = {
    "steps": [f"{c}_{k}_balance" for c in COMPONENTS for k in ("field", "step")]
             + ["cnv", "material_balance", "trials", "newton_iterations", "linear_iterations"],
    "blocks": [f"{c}_step_balance" for c in COMPONENTS],
}


def number(value):
    x = float(value)
    if not math.isfinite(x):
        raise ValueError("nonfinite benchmark result")
    return x


def validate(item, limits, label):
    maxima = item["maxima"]
    if not limits or maxima.keys() != limits.keys() or any(
            number(limits[k]) <= 0 or number(maxima[k]) < 0 for k in limits):
        raise ValueError(f"missing or invalid checks for {label}")
    if item["passed"] is not all(maxima[k] <= limits[k] for k in limits):
        raise ValueError(f"incorrect status for {label}")


def read_csv(path, models, expected):
    scope = path.stem
    count = 0
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"missing or duplicate header in {path}")
        for r in reader:
            count += 1
            model = models[r["case"]]
            step, time = int(r["step"]), number(r["time_s"])
            well = r.get("well")
            block = int(r["block"]) if "block" in r else None
            key = (scope, well, block)
            streams = model["streams"]
            series = streams.setdefault(key, dict(scope=scope, well=well, block=block,
                                                   role=r.get("role"), rows=[]))
            offset = int(scope != "blocks")
            if step != len(series["rows"]) + offset or step > model["steps"]:
                raise ValueError(f"missing or duplicate {scope} row at {r['case']}/{step}")
            if scope == "steps":
                dt = number(r["dt_s"])
                if dt <= 0 or not math.isclose(time, model["times"][-1]+dt):
                    raise ValueError(f"bad interval at {r['case']}/{step}")
                model["times"].append(time)
            if time != model["times"][step]:
                raise ValueError(f"misaligned {scope} time at {r['case']}/{step}")
            if scope == "wells" and (not well or not r["mode"] or r["role"] != series["role"]):
                raise ValueError("invalid or changing well identity")
            values = {}
            for k in PAIRED[scope]:
                left, right = r["tank_"+k], r["native_"+k]
                shut = k == "bhp_pa" and r["mode"] == "shut"
                values[k] = [None if shut and not left else number(left), number(right)]
            for k in MEASURED.get(scope, []):
                values[k] = [None, number(r[k])]
            series["rows"].append(dict(values=values, mode=r.get("mode")))
    if count != expected:
        raise ValueError(f"unexpected {scope} count")


def load(directory=RESULTS, cuda=None):
    cpu = json.loads((directory / "summary.json").read_text())
    gpu = json.loads((cuda or directory / "cuda.json").read_text())
    if cpu["backend"] != "cpu":
        raise ValueError("the paired tables must use Darcy CPU observations")
    if any(cpu["limits"].get(k) != v for k, v in gpu["limits"].items()):
        raise ValueError("CPU and CUDA checks use different limits")
    models = {}
    for c in cpu["cases"]:
        name = c["case"]
        if not name or name in models or c["steps"] < 1:
            raise ValueError(f"invalid case {name}")
        validate(c, cpu["limits"], name)
        models[name] = dict(c, streams={}, times=[0])
    if not models or models.keys() != gpu["cases"].keys():
        raise ValueError("CUDA and CPU case sets differ")
    if cpu["maxima"] != {k: max(c["maxima"][k] for c in models.values()) for k in cpu["limits"]}:
        raise ValueError("inconsistent CPU maxima")
    for summary, items in ((cpu, models), (gpu, gpu["cases"])):
        if summary["passed"] is not all(c["passed"] for c in items.values()):
            raise ValueError("inconsistent summary")
    for scope in ("steps", "blocks", "wells", "completions"):
        read_csv(directory / f"{scope}.csv", models, cpu["rows"][scope])

    for name, model in models.items():
        g = model["gpu"] = gpu["cases"][name]
        validate(g, gpu["limits"], name)
        n = model["steps"]
        streams = model["streams"]
        for scope in ("wells", "completions"):
            records = sum(len(s["rows"]) for s in streams.values() if s["scope"] == scope)
            if not records or records != g[scope] or g["steps"] != n:
                raise ValueError(f"CPU/CUDA sample counts disagree for {name}")
        for (scope, well, block), stream in streams.items():
            if len(stream["rows"]) != n + (scope == "blocks"):
                raise ValueError(f"truncated history for {name}")
            if scope == "completions" and (
                    ("wells", well, None) not in streams or ("blocks", None, block) not in streams):
                raise ValueError(f"unmapped completion in {name}")
            if scope == "wells" and not any(k[:2] == ("completions", well) for k in streams):
                raise ValueError(f"no completion for {well}")
        model["streams"] = list(streams.values())
    return dict(cases=list(models.values()), rows=cpu["rows"], source=cpu["source"],
                limits=cpu["limits"], cuda_limits=gpu["limits"], gpu=gpu["gpu"], cuda=gpu["cuda"],
                prior_startup=gpu.get("predates_injector_startup_fix", False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--cuda", type=Path, help="archived GPU check, defaults to cuda.json in the results folder")
    parser.add_argument("--output", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    data = json.dumps(load(args.results, args.cuda), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    template = (HERE / "report.html.in").read_text()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(template.replace("@@DATA@@", data.replace("<", r"\u003c")), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
