"""Compare independent reservoir-to-separator solves or replay recorded Darcy endpoints."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if __name__ == "__main__":
    sys.path[:0] = [str(ROOT), str(ROOT / "python")]

from bench.connected.compare import UNITS, OBSERVABLES, face_rate, initial, zeros
from bench.production.cases import DESIGNS
from bench.tank.compare import DAY, checked, storage
from rumbal import run
from rumbal.production import solve

LIMITS = dict(pressure_pa=0.1, bhp_pa=0.1, saturation=1e-8, rs=1e-6, rv=1e-10,
              relative_inventory=1e-8, relative_rate=1e-6, relative_export=1e-6,
              relative_transfer=1e-6, holdup=1e-7, coupling_pa=1e-3, pipe_pa=1e-3,
              **{f"{s}_{k}": 1e-8 for s in ("darcy", "rumbal")
                 for k in ("cell_balance", "cell_step_balance", "balance", "step_balance")})
TABLES = ("field", "tanks", "wells", "links", "ports")
PRESSURES = ("inlet_pressure_pa", "outlet_pressure_pa", "gravity_pa",
             "friction_pa", "acceleration_pa", "fitting_loss_pa")


def compact(step):
    """Keep only observations needed for replay, including both ends of each pipe."""
    g = step["gathering"]
    links = []
    for link in g["links"]:
        t = link["traverse"]
        profile = t["profile"]
        links.append({k: link[k] for k in ("from", "to", "fitting_loss_pa")}
                     | {k: t[k] for k in PRESSURES[:-1]}
                     | {end + "_gas_holdup": profile[i]["holdup"]["gas"] if profile else None
                        for end, i in (("inlet", 0), ("outlet", -1))})
    return {k: step[k] for k in ("time_s", "dt_s", "bhp_pa", "pressure_residual_pa",
                                  "rates_sm3_s", "exported_sm3", "transfer_error_sm3", "trials")} | {
        "links": links, "separator": g["separator"], "pipe_pa": g["max_abs_pressure_error_pa"],
        **{k: step[k] for k in ("inventory_error", "tanks", "production_sm3_s", "produced_sm3")
           if k in step}}


def observe(case, template, binary, darcy):
    return [compact(s) for s in solve(case, template, binary=binary, darcy=darcy)["states"]]


class Ledger:
    """Rebuild Darcy cell transfers from printed block states and completion flows."""
    def __init__(self, case):
        self.grid = case["reservoir"]
        self.cells = {t["id"]: t for t in self.grid["tanks"]}
        self.wells = {w["tank"]: w["id"] for w in case["wells"]}
        self.start = initial(self.grid)
        self.net = {t: zeros() for t in self.cells}
        self.incoming = {t: zeros() for t in self.cells}
        self.previous = {t: zeros() for t in self.cells}
        self.previous_r = {t: zeros() for t in self.cells}
        self.face_total = [zeros() for _ in self.grid["connections"]]

    def update(self, step, end, row):
        cells = {t["id"]: t for t in step["tanks"]}
        dt = step["dt_s"]
        for i, (edge, face) in enumerate(zip(self.grid["connections"], end["connections"], strict=True)):
            a, b = edge["from"], edge["to"]
            if (face["from"], face["to"]) != (a, b):
                raise ValueError("inconsistent connection order")
            dz = self.cells[a]["depth_m"] - self.cells[b]["depth_m"]
            rates = face_rate(self.grid, cells[a], cells[b], dz, edge["transmissibility_m3"])
            for c, q in rates.items():
                scale = max(UNITS[c]/DAY, abs(q))
                self.face_total[i][c] += dt * q
                row.check("relative_rate", (face["rate_sm3_s"][c]-q)/scale)
                row.check("relative_transfer", (face["transfer_sm3"][c]-self.face_total[i][c])
                          / max(UNITS[c], self.start[a][c], self.start[b][c]))
                self.net[a][c] -= dt * q
                self.net[b][c] += dt * q
                self.incoming[b if q >= 0 else a][c] += abs(dt * q)
        for tank in end["tanks"]:
            key = tank["id"]
            q = step["rates_sm3_s"][self.wells[key]] if key in self.wells else zeros()
            for c in UNITS:
                row.check("relative_rate", (tank["production_sm3_s"][c]-q[c])/max(UNITS[c]/DAY, q[c]))
                self.net[key][c] -= dt * q[c]

    def compare(self, row, r, d):
        key = r["id"]
        amounts = storage(dict(rock=self.cells[key]["rock"], pvt=self.grid["pvt"]), d)
        for k in OBSERVABLES:
            row.pair(k, r[k], d[k], "saturation" if k in ("so", "sw", "sg") else k)
        for c, unit in UNITS.items():
            scale = max(unit, self.start[key][c] + self.incoming[key][c])
            row.pair(c+"_inventory_sm3", r["inventory_sm3"][c], amounts[c], "relative_inventory", scale)
            actual = amounts[c] - self.start[key][c] - self.net[key][c]
            native = r["balance_error_sm3"][c]
            row.balances(c+"_balance", "cell_balance", native, actual, scale)
            row.balances(c+"_step_balance", "cell_step_balance", r["step_error_sm3"][c],
                         actual-self.previous[key][c], scale)
            row.check("rumbal_cell_balance", (r["inventory_sm3"][c] - self.start[key][c]
                      + r["produced_sm3"][c] - r["net_inflow_sm3"][c])/scale)
            row.check("rumbal_cell_step_balance", (native-self.previous_r[key][c])/scale)
            self.previous[key][c] = actual
            self.previous_r[key][c] = native


class Row(dict):
    def __init__(self, maxima, **fields):
        super().__init__(**fields, failures="")
        self.maxima = maxima

    def check(self, metric, value):
        error = abs(checked(value))
        self.maxima[metric] = max(self.maxima[metric], error)
        if error > LIMITS[metric]:
            self["failures"] = " ".join(sorted({metric, *self["failures"].split()}))

    def pair(self, key, a, b, metric=None, scale=1):
        self["rumbal_"+key], self["darcy_"+key] = checked(a), checked(b)
        if metric:
            self.check(metric, (a - b) / scale)

    def balances(self, key, metric, a, b, scale):
        self.pair(key, a/scale, b/scale)
        self.check("rumbal_"+metric, a/scale)
        self.check("darcy_"+metric, b/scale)


def compare(name, case, report, observed, tables):
    ledger = Ledger(case)
    maxima = dict.fromkeys(LIMITS, 0.0)
    well_ids = set(ledger.wells.values())
    periods = [p for p in case["schedule"] for _ in range(p["steps"])]
    previous = zeros()
    exports = [zeros(), zeros()]
    time = 0.0
    for n, (p, raw, d) in enumerate(zip(periods, report["states"], observed, strict=True), 1):
        dt = p["duration_s"] / p["steps"]
        time += dt
        r = compact(raw)
        end = raw["reservoir"]
        for s, cells in ((r, end["tanks"]), (d, d["tanks"])):
            if s["time_s"] != time or s["dt_s"] != dt or s["separator"]["pressure_pa"] != p["separator_pressure_pa"]:
                raise ValueError(f"{name} step {n}: inconsistent schedule")
            if [t["id"] for t in cells] != list(ledger.cells) or set(s["bhp_pa"]) != well_ids:
                raise ValueError(f"{name} step {n}: unmatched tank or well")

        def row(table, **fields):
            item = Row(maxima, case=name, step=n, time_s=time, dt_s=dt, **fields)
            tables[table].append(item)
            return item

        field = row("field", separator_pressure_pa=p["separator_pressure_pa"])
        ledger.update(d, end, field)
        for a, b in zip(end["tanks"], d["tanks"], strict=True):
            ledger.compare(row("tanks", tank=a["id"]), a, b)

        # Independently rebuild node pressures and hydraulic residuals.
        nodes = []
        for s in (r, d):
            if [(l["from"], l["to"]) for l in s["links"]] != [
                    (l["from"], l["to"]) for l in case["network"]["links"]]:
                raise ValueError(f"{name} step {n}: unmatched links")
            pressures = {l["from"]: l["inlet_pressure_pa"] for l in s["links"]}
            pressures[case["network"]["separator"]] = p["separator_pressure_pa"]
            nodes.append(pressures)
        for w in sorted(well_ids):
            well = row("wells", well=w)
            for k in ("bhp_pa", "pressure_residual_pa"):
                well.pair(k, r[k][w], d[k][w], "bhp_pa" if k == "bhp_pa" else None)
            for s, pressures in zip((r, d), nodes):
                well.check("coupling_pa", s["pressure_residual_pa"][w])
                well.check("coupling_pa", s["bhp_pa"][w] - pressures[w])
            for c, unit in UNITS.items():
                q = d["rates_sm3_s"][w][c]
                well.pair(c+"_sm3_s", r["rates_sm3_s"][w][c], q, "relative_rate", max(unit/DAY, q))

        for a, b in zip(r["links"], d["links"], strict=True):
            link = row("links", **{"from": a["from"], "to": a["to"]})
            for l, pressures in zip((a, b), nodes):
                drop = l["inlet_pressure_pa"] - l["outlet_pressure_pa"]
                link.check("pipe_pa", drop - l["gravity_pa"] - l["friction_pa"] - l["acceleration_pa"])
                link.check("pipe_pa", l["outlet_pressure_pa"] - l["fitting_loss_pa"] - pressures[l["to"]])
            for k in PRESSURES:
                link.pair(k, a[k], b[k], "pressure_pa")
            for k in ("inlet_gas_holdup", "outlet_gas_holdup"):
                if a[k] is None and b[k] is None:
                    link["rumbal_"+k] = link["darcy_"+k] = ""
                elif a[k] is None or b[k] is None:
                    raise ValueError(f"{name} step {n}: inconsistent stagnant link")
                else:
                    link.pair(k, a[k], b[k], "holdup")

        for s in (r, d):
            field.check("pipe_pa", s["pipe_pa"])
        for port in UNITS:
            outlet = row("ports", port=port)
            for c, unit in UNITS.items():
                q, v = (s["separator"][port+"_sm3_s"][c] for s in (r, d))
                outlet.pair(c+"_sm3_s", q, v, "relative_rate", max(unit/DAY, v))
                exports[0][c] += q * dt
                exports[1][c] += v * dt

        for c, unit in UNITS.items():
            prod = d["produced_sm3"][c]
            scale = max(unit, prod, math.fsum(t[c] for t in ledger.start.values()))
            amount = max(unit, prod)
            inventory = math.fsum(t["inventory_sm3"][c] for t in end["tanks"])
            field.check("rumbal_balance", (inventory - end["inventory_sm3"][c])/scale)
            field.check("rumbal_balance", (inventory - report["initial"]["inventory_sm3"][c]
                        + r["exported_sm3"][c])/scale)
            for key, metric in (("balance_error_sm3", "rumbal_balance"),
                                ("step_error_sm3", "rumbal_step_balance")):
                field.check(metric, end[key][c]/scale)
            field.pair(c+"_produced_sm3", end["produced_sm3"][c], prod, "relative_export", amount)
            field.pair(c+"_export_sm3", r["exported_sm3"][c], d["exported_sm3"][c], "relative_export", amount)
            field.pair(c+"_transfer_sm3", r["transfer_error_sm3"][c], d["transfer_error_sm3"][c])
            for s, total, production in ((r, exports[0], end["produced_sm3"]), (d, exports[1], d["produced_sm3"])):
                field.check("relative_transfer", (total[c] - production[c])/amount)
                field.check("relative_transfer", (total[c] - s["exported_sm3"][c])/amount)
                field.check("relative_transfer", s["transfer_error_sm3"][c]/amount)
            # Native Darcy inventory discrepancy + separator excess over FIELD total.
            balance = d["inventory_error"][c]*scale + d["exported_sm3"][c] - prod
            field.balances(c+"_balance", "balance", raw["balance_error_sm3"][c], balance, scale)
            field.balances(c+"_step_balance", "step_balance", raw["step_error_sm3"][c], balance-previous[c], scale)
            previous[c] = balance
            for s in (r, d):
                feed = s["separator"]["feed_sm3_s"][c]
                wells = math.fsum(v[c] for v in s["rates_sm3_s"].values())
                ports = math.fsum(s["separator"][port+"_sm3_s"][c] for port in UNITS)
                field.check("relative_rate", (wells-feed)/max(unit/DAY, feed))
                field.check("relative_rate", (ports-feed)/max(unit/DAY, feed))
            rate = d["production_sm3_s"][c]
            field.pair(c+"_sm3_s", r["separator"]["feed_sm3_s"][c], rate, "relative_rate", max(unit/DAY, rate))
            field.check("relative_rate", (d["separator"]["feed_sm3_s"][c]-rate)/max(unit/DAY, rate))
    return dict(case=name, steps=len(observed), maxima=maxima,
                passed=all(v <= LIMITS[k] for k, v in maxima.items()),
                rumbal_trials=sum(s["trials"] for s in report["states"]),
                darcy_trials=sum(s["trials"] for s in observed))


def benchmark(output, binary, darcy, saved=False):
    tables = {k: [] for k in TABLES}
    cases, reference = [], {}
    if saved:
        reference = json.loads((HERE / "results/reference.json").read_text())
    for name in DESIGNS:
        stem = HERE / "cases" / name
        case = json.loads(stem.with_suffix(".json").read_text())
        report = run(case, binary=binary)
        if not saved:
            reference[name] = observe(case, stem.with_suffix(".DATA.in"), binary, darcy)
        result = compare(name, case, report, reference[name], tables)
        cases.append(result)
        failures = {k: v for k, v in result["maxima"].items() if v > LIMITS[k]}
        print(name, failures or "passed", flush=True)
    summary = dict(limits=LIMITS, cases=cases, passed=all(c["passed"] for c in cases),
                   source="saved" if saved else "live",
                   maxima={k: max(c["maxima"][k] for c in cases) for k in LIMITS},
                   rows={k: len(v) for k, v in tables.items()})
    output.mkdir(parents=True, exist_ok=True)
    for table, rows in tables.items():
        with (output / f"{table}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    if not saved and summary["passed"]:
        (output / "reference.json").write_text(json.dumps(reference, allow_nan=False)+"\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved", action="store_true", help="replay the recorded Darcy observations")
    parser.add_argument("--darcy", default=os.environ.get("DARCY_BIN", "darcy"))
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", ROOT / "target/release/rumbal"))
    parser.add_argument("--output", type=Path, default=ROOT / "target/production-results")
    args = parser.parse_args()
    summary = benchmark(args.output, args.rumbal, args.darcy, args.saved)
    if not summary["passed"]:
        raise SystemExit("production benchmark outside limits")


if __name__ == "__main__":
    main()
