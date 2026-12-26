#!/usr/bin/env python3
"""Compare paired communicating tank and Darcy decks at every accepted step.

Darcy exposes block states and field totals. Reconstruct cell storage and
face flows from its own block outputs, independently of the Rumbal trajectory.
Replay each prefix for the full-precision native field balance diagnostic.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parents[1]))

from bench.tank import compare as single
from bench.tank.compare import checked, coefficients, interpolate, storage

UNITS = {c: unit for c, unit, *_ in single.COMPONENTS}
OBSERVABLES = ("pressure_pa", "so", "sw", "sg", "rs", "rv")
TABLES = ("timesteps", "connections", "field")
LIMITS = {
    **single.LIMITS,
    "relative_net_inflow": 1e-8,
    "relative_rate": 1e-6,
    "relative_transfer": 1e-6,
    **{f"{solver}_field_relative_{term}": 1e-8 for solver in ("rumbal", "darcy")
       for term in ("balance", "step_balance")},
}


def zeros():
    return dict.fromkeys(UNITS, 0.0)


def properties(case, state):
    """Local densities and principal component mobilities in oil, water, gas order."""
    sw, sg = state["sw"], state["sg"]
    ow, go = case["relperm"]["water_oil"], case["relperm"]["gas_oil"]

    def kr(table, s, column):
        x = min(max(s, table[0]["s"]), table[-1]["s"])
        return interpolate(table, "s", x, lambda row: row[column])

    swc = ow[0]["s"]
    water = max(sw - swc, 0.0)
    h = water + sg
    a, b = kr(ow, swc + h, "kro"), kr(go, h, "kro")
    oil = (a + b) / 2 if h < 1e-10 else (water * a + sg * b) / h
    relative = oil, kr(ow, sw, "kr"), kr(go, sg, "kr")
    mob = coefficients(case["pvt"], state, mobility=True)
    bo, bw, bg = coefficients(case["pvt"], state)
    rho = case["density_kg_m3"]
    density = (bo * (rho["oil"] + state["rs"] * rho["gas"]), bw * rho["water"],
               bg * (rho["gas"] + state["rv"] * rho["oil"]))
    return density, tuple(k * m for k, m in zip(relative, mob))


def face_rate(case, left, right, dz, trans):
    """Apply the native three-phase law even across numerical aquifer faces."""
    a, ma = properties(case, left)
    b, mb = properties(case, right)
    rates, up = [], []
    for k in range(3):
        dp = left["pressure_pa"] - right["pressure_pa"] - 9.80665 * dz * (a[k] + b[k]) / 2
        up.append(left if dp >= 0 else right)
        rates.append(trans * dp * (ma if dp >= 0 else mb)[k])
    oil, water, gas = rates
    return dict(oil=oil + up[2]["rv"] * gas, water=water, gas=gas + up[0]["rs"] * oil)


def well_locations(case):
    """Field totals determine cell sources only for one fixed location per well type."""
    controls = [c for period in case["schedule"] for c in period.get("controls", [])]

    def location(key):
        ids = {c["tank"] for c in controls if key in c}
        if len(ids) > 1:
            raise ValueError(f"cannot allocate field totals to multiple {key} locations")
        return next(iter(ids), None)

    return location("producer"), location("injection_sm3_s")


def observations(case, path, darcy):
    producer, _ = well_locations(case)
    rows, errors = single.darcy_history(darcy, path, len(case["tanks"]))
    for row, error in zip(rows, errors, strict=True):
        field = single.darcy_state(row)
        if (producer is None) != (field["bhp_pa"] is None):
            raise ValueError("unmatched producer BHP")
        cells = []
        for i, tank in enumerate(case["tanks"], 1):
            block = single.darcy_state(row, i)
            cells.append(dict(id=tank["id"], **{k: block[k] for k in OBSERVABLES},
                              bhp_pa=block["bhp_pa"] if tank["id"] == producer else None))
        yield dict(time_s=field["time_s"], tanks=cells, native_error=dict(zip(UNITS, error, strict=True)),
                   produced_sm3=field["produced_sm3"], injected_sm3=field["injected_sm3"])


def initial(case):
    return {t["id"]: storage(dict(rock=t["rock"], pvt=case["pvt"]), t["initial"])
            for t in case["tanks"]}


def reconstruct(case, observed):
    """Populate the Darcy ledger without consulting any Rumbal outputs."""
    if case.get("aquifers"):
        raise ValueError("these native decks require explicit water cells for aquifers")
    producer, injector = well_locations(case)
    tanks = {t["id"]: t for t in case["tanks"]}
    first = initial(case)
    incoming = {key: zeros() for key in tanks}
    net = {key: zeros() for key in tanks}
    total = [zeros() for _ in case["connections"]]
    gross = [zeros() for _ in case["connections"]]
    previous_time = 0.0
    for obj in observed:
        dt = obj["time_s"] - previous_time
        previous_time = obj["time_s"]
        if checked(dt) <= 0 or [s["id"] for s in obj["tanks"]] != list(tanks):
            raise ValueError("invalid Darcy time or block order")
        if injector is None and any(obj["injected_sm3"].values()):
            raise ValueError("unmatched injector")
        if producer is None and any(obj["produced_sm3"].values()):
            raise ValueError("unmatched producer")
        cells = {s["id"]: s for s in obj["tanks"]}
        obj["connections"] = []
        for i, edge in enumerate(case["connections"]):
            a, b = edge["from"], edge["to"]
            dz = tanks[a]["depth_m"] - tanks[b]["depth_m"]
            rate = face_rate(case, cells[a], cells[b], dz, edge["transmissibility_m3"])
            for c in UNITS:
                dv = checked(rate[c]) * dt
                net[a][c] -= dv
                net[b][c] += dv
                incoming[b if dv >= 0 else a][c] += abs(dv)
                total[i][c] += dv
                gross[i][c] += abs(dv)
            obj["connections"].append({**edge, "rate_sm3_s": rate, "transfer_sm3": total[i].copy(),
                                       "throughput": gross[i].copy()})

        for key, d in cells.items():
            d["inventory_sm3"] = storage(dict(rock=tanks[key]["rock"], pvt=case["pvt"]), d)
            d["net_inflow_sm3"] = net[key].copy()
            d["injected_sm3"] = obj["injected_sm3"] if key == injector else zeros()
            d["produced_sm3"] = obj["produced_sm3"] if key == producer else zeros()
            d["scale"], d["balance_sm3"] = {}, {}
            for c, unit in UNITS.items():
                available = first[key][c] + d["injected_sm3"][c]
                produced = d["produced_sm3"][c]
                d["scale"][c] = max(available + incoming[key][c], produced, unit)
                d["balance_sm3"][c] = d["inventory_sm3"][c] - available + produced - net[key][c]

        obj["inventory_sm3"], obj["scale"], obj["balance_sm3"] = {}, {}, {}
        for c, unit in UNITS.items():
            available = math.fsum(v[c] for v in first.values()) + obj["injected_sm3"][c]
            produced = obj["produced_sm3"][c]
            scale = obj["scale"][c] = max(available, produced, unit)
            residual = obj["balance_sm3"][c] = checked(obj["native_error"][c]) * scale
            obj["inventory_sm3"][c] = available - produced + residual
        yield obj


class Row(dict):
    """Collect every measured pair even on a tolerance failure."""
    def __init__(self, maxima, **columns):
        super().__init__(**columns, failures="")
        self.maxima = maxima

    def check(self, metric, value):
        error = abs(checked(value))
        self.maxima[metric] = max(self.maxima[metric], error)
        if error > LIMITS[metric]:
            self["failures"] = " ".join(sorted({metric, *self["failures"].split()}))

    def pair(self, field, left, right):
        self["rumbal_" + field] = checked(left)
        self["darcy_" + field] = checked(right)
        return left - right


def consistent(actual, expected, scale, key):
    if abs(checked(actual - expected)) > 1e-11 * scale:
        raise ValueError(f"inconsistent Rumbal {key}: {actual} vs {expected}")


def ledger(row, r, d, first, previous, field=False):
    terms = ["inventory", "produced", "injected"]
    if not field:
        terms.append("net_inflow")
    for c in UNITS:
        scale = row[f"{c}_scale_sm3"] = d["scale"][c]
        for term in terms:
            key = term + "_sm3"
            diff = row.pair(f"{c}_{key}", r[key][c], d[key][c])
            row.check("relative_" + term, diff / scale)
            if field:
                consistent(r[key][c], math.fsum(s[key][c] for s in r["tanks"]), scale, key)
        if field:
            observed = math.fsum(s["inventory_sm3"][c] for s in d["tanks"])
            row.check("darcy_reconstruction", (observed - d["inventory_sm3"][c]) / scale)
        r_err, d_err = r["balance_error_sm3"][c], d["balance_sm3"][c]
        actual = (r["inventory_sm3"][c] - first[c] + r["produced_sm3"][c] - r["injected_sm3"][c]
                  - (0 if field else r["net_inflow_sm3"][c]))
        consistent(r_err, actual, scale, f"{c} balance")
        # Difference dimensional residuals before applying the current scale.
        last_r, last_d = previous[c]
        r_step, d_step = r["step_error_sm3"][c], d_err - last_d
        consistent(r_step, r_err - last_r, scale, f"{c} interval balance")
        previous[c] = (r_err, d_err)
        for term, left, right in (("balance", r_err, d_err), ("step_balance", r_step, d_step)):
            row.pair(f"{c}_{term}_sm3", left, right)
            # Retain the exact native normalized diagnostic for subsequent replay.
            native = d["native_error"][c] if field and term == "balance" else right / scale
            row.pair(f"{c}_relative_{term}", left / scale, native)
            prefix = "field_" if field else ""
            row.check(f"rumbal_{prefix}relative_{term}", left / scale)
            row.check(f"darcy_{prefix}relative_{term}", native)


def compare(name, case, states, observed):
    dts = [p["duration_s"] / p["steps"] for p in case["schedule"] for _ in range(p["steps"])]
    if not dts or len(states) != len(dts) + 1 or states[0]["time_s"] != 0:
        raise ValueError(f"{name}: missing or misaligned Rumbal states")
    first = initial(case)
    aggregate = {c: math.fsum(x[c] for x in first.values()) for c in UNITS}
    for cell, key in zip(states[0]["tanks"], first, strict=True):
        if cell["id"] != key:
            raise ValueError(f"{name}: unexpected tank order")
        for c, unit in UNITS.items():
            consistent(cell["inventory_sm3"][c], first[key][c], max(unit, first[key][c]), "initial inventory")

    tables = {k: [] for k in TABLES}
    maxima = dict.fromkeys(LIMITS, 0.0)
    previous = {key: dict.fromkeys(UNITS, (0.0, 0.0)) for key in [*first, None]}
    transfers = [zeros() for _ in case["connections"]]
    t = 0.0
    steps = zip(dts, states[1:], reconstruct(case, observed), strict=True)
    for step, (dt, r, d) in enumerate(steps, 1):
        t += dt
        base = dict(case=name, step=step, time_s=t)
        if not all(math.isclose(x["time_s"], t, rel_tol=1e-13, abs_tol=1e-6) for x in (r, d)):
            raise ValueError(f"{name}: time mismatch at step {step}")
        net = {key: zeros() for key in first}
        for j, (left, right) in enumerate(zip(r["connections"], d["connections"], strict=True)):
            a, b = right["from"], right["to"]
            if (left["from"], left["to"]) != (a, b):
                raise ValueError(f"{name}: unmatched connection at step {step}")
            row = Row(maxima, **base, **{"from": a, "to": b})
            for c, unit in UNITS.items():
                amount = left["transfer_sm3"][c]
                net[a][c] -= amount
                net[b][c] += amount
                scale = max(unit, right["throughput"][c])
                consistent(amount, transfers[j][c] + dt * left["rate_sm3_s"][c], scale, "face transfer")
                transfers[j][c] = amount
                rate_scale = max(abs(right["rate_sm3_s"][c]), unit / dt)
                for term, units, denominator in (("rate", "sm3_s", rate_scale), ("transfer", "sm3", scale)):
                    key = f"{term}_{units}"
                    row[f"{c}_{term}_scale_{units}"] = denominator
                    diff = row.pair(f"{c}_{key}", left[key][c], right[key][c])
                    row.check("relative_" + term, diff / denominator)
            tables["connections"].append(row)
        cells = zip(case["tanks"], r["tanks"], d["tanks"], strict=True)
        for block, (tank, left, right) in enumerate(cells, 1):
            key = tank["id"]
            if left["id"] != key:
                raise ValueError(f"{name}: unmatched tank {key} at step {step}")
            row = Row(maxima, **base, tank=key, block=block, aquifer=tank.get("aquifer", False),
                      phase=left["phase"], active_control=left["active_control"])
            for k in OBSERVABLES:
                diff = row.pair(k, left[k], right[k])
                row.check("saturation" if k in ("sw", "sg", "so") else k, diff)
            if left["bhp_pa"] is None and right["bhp_pa"] is None:
                row["rumbal_bhp_pa"] = row["darcy_bhp_pa"] = None
            elif left["bhp_pa"] is None or right["bhp_pa"] is None:
                raise ValueError(f"{name}: unmatched BHP at {key} step {step}")
            else:
                row.check("bhp_pa", row.pair("bhp_pa", left["bhp_pa"], right["bhp_pa"]))
            stored = storage(dict(rock=tank["rock"], pvt=case["pvt"]), left)
            for c in UNITS:
                consistent(left["inventory_sm3"][c], stored[c], right["scale"][c], f"{c} storage")
                consistent(left["net_inflow_sm3"][c], net[key][c], right["scale"][c], "net inflow")
            ledger(row, left, right, first[key], previous[key])
            tables["timesteps"].append(row)
        row = Row(maxima, **base)
        ledger(row, r, d, aggregate, previous[None], field=True)
        tables["field"].append(row)
    failures = {row["step"] for rows in tables.values() for row in rows if row["failures"]}
    return tables, dict(steps=len(dts), cell_steps=len(tables["timesteps"]),
                        connection_steps=len(tables["connections"]), failed_steps=len(failures),
                        max_abs=maxima, darcy_options=single.darcy_options(len(first)))


def saved_observations(directory):
    """Read only Darcy observations, leaving derived quantities for a fresh audit."""
    by_case = {}
    with (directory / "field.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            history = by_case.setdefault(row["case"], [])
            if int(row["step"]) != len(history) + 1:
                raise ValueError("missing or reordered saved field step")

            def components(key):
                return {c: checked(float(row[f"darcy_{c}_{key}"])) for c in UNITS}
            history.append(dict(time_s=float(row["time_s"]), tanks=[],
                                native_error=components("relative_balance"),
                                produced_sm3=components("produced_sm3"),
                                injected_sm3=components("injected_sm3")))
    with (directory / "timesteps.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            step = int(row["step"])
            history = by_case[row["case"]]
            if not 1 <= step <= len(history):
                raise ValueError("invalid saved block step")
            obj = history[step - 1]
            if int(row["block"]) != len(obj["tanks"]) + 1 or float(row["time_s"]) != obj["time_s"]:
                raise ValueError("misaligned saved block")
            bhp = row["darcy_bhp_pa"]
            obj["tanks"].append(dict(id=row["tank"], bhp_pa=float(bhp) if bhp else None,
                                     **{k: checked(float(row["darcy_" + k])) for k in OBSERVABLES}))
    return by_case


def suite(rumbal, darcy=None, directory=HERE / "cases", saved=HERE / "results"):
    names = {p.stem for p in directory.glob("*.json")}
    if not names or names != {p.stem for p in directory.glob("*.DATA")}:
        raise ValueError("empty or unmatched fixtures")
    if darcy is None:
        references = saved_observations(saved)
        if set(references) != names:
            raise ValueError("unmatched saved cases")
    tables, cases = {k: [] for k in TABLES}, {}
    for name in sorted(names):
        path = directory / f"{name}.json"
        case = json.loads(path.read_text())
        result = json.loads(single.run([rumbal, "run", path]).stdout)
        if result["kind"] != "connected_black_oil" or result["schema_version"] != 1:
            raise ValueError(f"{name}: unexpected report schema")
        data = references[name] if darcy is None else observations(case, path.with_suffix(".DATA"), darcy)
        try:
            rows, cases[name] = compare(name, case, result["states"], data)
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"{name}: {exc}") from exc
        for k in TABLES:
            tables[k].extend(rows[k])
    counts = {key: sum(c[key] for c in cases.values())
              for key in ("steps", "cell_steps", "connection_steps", "failed_steps")}
    maxima = {key: max(c["max_abs"][key] for c in cases.values()) for key in LIMITS}
    return tables, dict(**counts, limits=LIMITS, max_abs=maxima, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", "rumbal"))
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--darcy", default=os.environ.get("DARCY_BIN", "darcy"))
    source.add_argument("--saved", action="store_true", help="replay saved Darcy observations")
    parser.add_argument("--output", type=Path, default=HERE.parents[1] / "target" / "connected-results")
    args = parser.parse_args()
    try:
        tables, summary = suite(args.rumbal, None if args.saved else args.darcy)
        args.output.mkdir(parents=True, exist_ok=True)
        for name, rows in tables.items():
            with (args.output / f"{name}.csv").open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        (args.output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"comparison failed: {exc}\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "cases"}, indent=2, allow_nan=False))
    if summary["failed_steps"]:
        parser.exit(1, f"tolerances exceeded, see {args.output}\n")


if __name__ == "__main__":
    main()
