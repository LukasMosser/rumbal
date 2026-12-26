"""Build the standalone SPE9 timestep and completion inspector from the paired CSVs."""
import argparse
import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENGINES = ("flow", "cpu", "cuda")
ERRORS = ("p", "sw", "sg", "so", "rs", "bhp")
STEP = ("day", "dt", *ENGINES, "before",
        *(f"{e}_{k}" for e in ("cpu", "cuda", "pair") for k in ERRORS),
        *(f"{e}_{k}" for e in ENGINES for k in ("balance", "interval")))
QUANTITIES = ("p", "sw", "sg", "bhp", "head", "oil", "water", "gas")
PERF = tuple(f"{engine}_{q}" for q in QUANTITIES for engine in ENGINES)


def read_rows(path, keys):
    with path.open(newline="", encoding="utf-8") as f:
        rows = csv.DictReader(f)
        header = rows.fieldnames or []
        missing = set(keys).difference(header)
        if missing or len(header) != len(set(header)):
            raise ValueError(f"{path} has missing or duplicate columns {sorted(missing)}")
        for row in rows:
            values = {}
            for key in keys:
                if key in {"well", "component", "engine"}:
                    values[key] = row[key]
                else:
                    val = float(row[key])
                    if not math.isfinite(val):
                        raise ValueError(f"{path}:{rows.line_num} has nonfinite {key}")
                    values[key] = val
            yield values


def load(folder):
    steps = list(read_rows(folder / "steps.csv", STEP))
    if not steps:
        raise ValueError("no accepted intervals")
    index = {}
    day = 0.
    for i, step in enumerate(steps):
        if (step["day"] <= day or step["dt"] <= 0.
                or abs(step["day"] - day - step["dt"]) > 1e-8):
            raise ValueError(f"invalid SPE9 timestep ending at {step['day']}")
        if any(step[k] < 0 for k in STEP[6:]):
            raise ValueError(f"negative absolute statistic at {step['day']}")
        day = step["day"]
        index[day] = i
        step["ledger"] = {}

    components = ("oil", "water", "gas")
    keys = ("inventory", "interval_error", "cumulative_error", "interval_scaled", "cumulative_scaled")
    for r in read_rows(folder / "balances.csv", ("day", "dt", "component", "engine", *keys)):
        i = index.get(r["day"])
        e, c = r["engine"], r["component"]
        if i is None or steps[i]["dt"] != r["dt"] or e not in ENGINES or c not in components:
            raise ValueError("unknown component, engine or interval")
        ledger = steps[i]["ledger"].setdefault(e, {})
        if c in ledger:
            raise ValueError("duplicate component balance")
        ledger[c] = {k: r[k] for k in keys}
    for s in steps:
        for e in ENGINES:
            ledger = s["ledger"].get(e, {})
            if len(ledger) != 3:
                raise ValueError("incomplete component balances")
            for metric, column in (("interval", "interval_scaled"), ("balance", "cumulative_scaled")):
                if max(abs(a[column]) for a in ledger.values()) != s[e+"_"+metric]:
                    raise ValueError("inconsistent component balances")

    # Preserve full precision for differences of nearly equal numbers. Store
    # each time series only once, indexed by well and one-based global cell.
    wells = {"INJE1": {}, **{f"PRODU{i}": {} for i in range(2, 27)}}
    for r in read_rows(folder / "completions.csv", ("day", "well", "block", *PERF)):
        name, block = r["well"], int(r["block"])
        if name not in wells or block != r["block"] or not 1 <= block <= 9000:
            raise ValueError(f"unknown completion {name} {r['block']}")
        series = wells[name].setdefault(block, [None] * len(steps))
        i = index.get(r["day"])
        if i is None or series[i] is not None:
            raise ValueError(f"unmatched or duplicate completion at {r['day']} {name} {block}")
        series[i] = [r[key] for key in PERF]
    for name, cells in wells.items():
        expected = list(range(6600, 9001, 600)) if name == "INJE1" else None
        if not expected and cells and 600 < min(cells) <= 1200:
            expected = [min(cells) + 600 * j for j in range(3)]
        if sorted(cells) != expected or any(None in series for series in cells.values()):
            raise ValueError(f"incorrect SPE9 completion history for {name}")
    return {"steps": steps, "wells": wells, "quantities": QUANTITIES}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=HERE / "results")
    p.add_argument("--output", type=Path, default=HERE.parents[1] / "target/spe9.html")
    args = p.parse_args()
    payload = json.dumps(load(args.results), allow_nan=False, separators=(",", ":"))
    template = (HERE / "report.html.in").read_text(encoding="utf-8")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(template.replace("@@DATA@@", payload.replace("<", r"\u003c")), encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
    main()
