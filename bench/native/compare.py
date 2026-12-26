"""Pair the native coupling with independent Rumbal black-oil forecasts.

The two reservoir paths solve their own well controls. No accepted or trial
observation from Darcy is supplied to the tank or vice versa.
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
ROOT = HERE.parents[1]
if __name__ == "__main__":
    sys.path[:0] = [str(ROOT), str(ROOT / "python")]

from bench.connected.compare import UNITS, OBSERVABLES, face_rate, initial, properties, zeros
from bench.native import cases
from bench.tank.compare import DAY, checked, coefficients, interpolate, storage
from rumbal import run
from rumbal.production import _couple

LIMITS = dict(pressure_pa=0.1, bhp_pa=0.1, head_pa=0.1, saturation=1e-8, rs=1e-6, rv=1e-10,
              relative_inventory=1e-8, relative_rate=1e-6, relative_volume=1e-6,
              relative_transfer=1e-10, cell_balance=1e-8, field_balance=1e-8,
              step_balance=1e-8, coupling_pa=1e-3, cnv=1e-11, material_balance=1e-11)
TABLES = ("steps", "blocks", "wells", "completions")


def sum_rates(vectors):
    rows = list(vectors)
    return {c: math.fsum(q[c] for q in rows) for c in UNITS}


def injection(grid, cells, well, control, head):
    """Invert monotone injection deliverability at a given end state by bisection."""
    k = list(UNITS).index(well.phase)
    lines = []
    for block in well.blocks:
        cell = cells[block - 1]
        _, mob = properties(grid, cell)
        inv_b = coefficients(grid["pvt"], cell)
        mobility = sum(m / b for m, b in zip(mob, inv_b))
        lines.append((cell["pressure_pa"] - head[block], well.connection * mobility * inv_b[k]))

    def flows(p):
        return [s * max(p - base, 0.) for base, s in lines]

    mode = control["control"]
    if mode == "shut":
        return None, [0.] * len(lines)
    if mode == "bhp":
        bhp = control["pressure_pa"]
    else:
        lo, bhp = 0., control["max_bhp_pa"]
        for _ in range(64):
            mid = (lo + bhp) / 2
            if sum(flows(mid)) < control["rate_sm3_s"]:
                lo = mid
            else:
                bhp = mid
    return bhp, flows(bhp)


def column(grid, well, previous):
    """Two zones, datum at the upper zone. The lower stream fills the segment."""
    a, b = well.blocks
    upper, lower = (grid["tanks"][i - 1] for i in (a, b))
    key = "injection_sm3_s" if well.injector else "production_sm3_s"
    s = previous["reservoir"]["tanks"][b - 1] if previous else lower["initial"]
    q = s.get(key, zeros())
    if not any(q.values()):
        rho = properties(grid, s)[0][list(UNITS).index(well.phase)]
    else:
        # The vertical fixtures use dry gas (Rv = 0). Evaluate the
        # segment flash at the previous pressure halfway down its column.
        p = previous["perf_bhp"][b] - 0.5 * previous["heads"][b]
        oil = grid["pvt"]["oil"]
        rs = 0.
        if oil["model"] == "live" and q["oil"] > 0.:
            curve = [dict(p=row["points"][0]["pressure_pa"], rs=row["rs"]) for row in oil["branches"]]
            rs = min(q["gas"] / q["oil"], interpolate(curve, "p", p, lambda row: row["rs"]))
        bo, bw, bg = coefficients(grid["pvt"], dict(pressure_pa=p, rs=rs, rv=0.))
        volume = q["oil"]/bo + q["water"]/bw + (q["gas"] - rs*q["oil"])/bg
        rho = sum(q[c] * grid["density_kg_m3"][c] for c in UNITS) / volume
    return {a: 0., b: 9.80665 * (lower["depth_m"] - upper["depth_m"]) * rho}


def vertical(case, tank, wells, binary):
    """Independent common-pressure solution over one tank per perforation.

    Each evaluation replays accepted *tank* controls and appends one trial.
    Unknowns are the producer datum BHP and, in waterfloods, two scaled
    water allocation rates. They close simultaneously with the surface tree.
    """
    grid = tank["reservoir"]
    fluid = case["fluid"]
    lower, upper = fluid["min_pressure_pa"], fluid["max_pressure_pa"]
    scale = 1e-9  # standard m³/(s Pa), a coordinate scale only
    start = {"P1": case["wells"][0]["initial_bhp_pa"]}
    if "IW" in wells:
        start.update({f"q{i}": lower + .0005 / scale for i in wells["IW"].blocks})
    history, states = [], []
    for period in case["schedule"]:
        dt = period["duration_s"] / period["steps"]
        for _ in range(period["steps"]):
            heads = {}
            for well in wells.values():
                heads.update(column(grid, well, states[-1] if states else None))
            if not states and "IW" in wells:
                # The injected composition is already known at startup.
                # Predict pressure from the initial cell states by bisection,
                # then refresh the lower segment if it carries water.
                cold = [tank["initial"] for tank in grid["tanks"]]
                well = wells["IW"]
                pressure, split = injection(grid, cold, well, period["injectors"][0], heads)
                a, b = well.blocks
                if split[1] > 0.:
                    midpoint = pressure + heads[b] / 2
                    inv_bw = coefficients(grid["pvt"], dict(pressure_pa=midpoint, rs=0., rv=0.))[1]
                    dz = grid["tanks"][b-1]["depth_m"] - grid["tanks"][a-1]["depth_m"]
                    heads[b] = dz * 9.80665 * grid["density_kg_m3"]["water"] * inv_bw

            def evaluate(x):
                controls, perf = [], {}
                for i in wells["P1"].blocks:
                    perf[i] = x["P1"] + heads[i]
                    control = dict(type="bhp", pressure_pa=perf[i])
                    producer = dict(connection_m3=wells["P1"].connection, control=control)
                    controls.append(dict(tank=f"T{i}", producer=producer))
                if "IW" in wells:
                    for i in wells["IW"].blocks:
                        q = dict(zeros(), water=(x[f"q{i}"] - lower) * scale)
                        controls.append(dict(tank=f"T{i}", injection_sm3_s=q))
                step = dict(duration_s=dt, steps=1, controls=controls)
                model = dict(grid, kind="connected_black_oil", schedule=history + [step])
                report = run(model, binary=binary)
                end = report["states"][-1]
                cells = end["tanks"]
                rates = {"P1": sum_rates(c["production_sm3_s"] for c in cells)}
                g = run(dict(kind="gathering", schema_version=1, network=case["network"], fluid=fluid,
                             rates_sm3_s=rates, separator_pressure_pa=period["separator_pressure_pa"]),
                        binary=binary)
                residual = {"P1": x["P1"] - g["pressures_pa"]["P1"]}
                if "IW" in wells:
                    bhp, rates_i = injection(grid, cells, wells["IW"], period["injectors"][0], heads)
                    for i, q in zip(wells["IW"].blocks, rates_i):
                        residual[f"q{i}"] = x[f"q{i}"] - lower - q / scale
                        perf[i] = bhp + heads[i]
                return dict(controls=step, reservoir=end, initial=report["states"][0],
                            bhp_pa=dict(P1=x["P1"]), pressure_residual_pa=residual,
                            rates_sm3_s=rates, modes=dict(P1="flowing"), restriction_pa=dict(P1=0.),
                            gathering=g, exported_sm3=end["produced_sm3"], coords=x,
                            heads=heads, perf_bhp=perf, dt_s=dt, time_s=end["time_s"])

            accepted = _couple(evaluate, start, lower, upper)
            start = accepted.pop("coords")
            history.append(accepted.pop("controls"))
            states.append(accepted)
    return dict(initial=states[0]["initial"], states=states)


def reference(name, case, model, wells, binary):
    return vertical(case, model, wells, binary) if name in cases.VERTICAL else run(model, binary=binary)


def observe(name, binary, backend):
    """Keep native reservoir, well, transfer and boundary data for CI replay."""
    base = cases.HERE / name
    cmd = [binary, "run", base.with_suffix(".json"), base.with_suffix(".DATA"), "--backend", backend]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    if p.returncode:
        raise ValueError(f"{name}: native driver failed: {p.stderr.strip()}")
    result = json.loads(p.stdout)
    if result["kind"] != "native_production" or result["schema_version"] != 1 or result["backend"] != backend:
        raise ValueError(f"{name}: unexpected native schema or backend")
    for step in result["states"]:
        surface = step["gathering"]
        step["gathering"] = {k: surface[k] for k in ("pressures_pa", "separator", "max_abs_pressure_error_pa")}
    return result


class Audit:
    def __init__(self, name, tables):
        self.name = name
        self.tables = tables
        self.maxima = dict.fromkeys(LIMITS, 0.)
        self.where = {}
        self.n = 0
        self.time = 0.

    def row(self, table, **context):
        row = dict(case=self.name, step=self.n, time_s=self.time, **context)
        self.tables[table].append(row)
        return row

    def check(self, metric, error):
        value = abs(checked(error))
        if value > self.maxima[metric]:
            self.maxima[metric] = value
            if value > LIMITS[metric]:
                self.where[metric] = self.n

    def pair(self, row, key, left, right, metric, scale=1.):
        row["tank_" + key], row["native_" + key] = checked(left), checked(right)
        self.check(metric, (left - right) / scale)

    def require(self, condition, msg):
        if not condition:
            raise ValueError(f"{self.name} step {self.n}: {msg}")

    def stream(self, row, key, expected, reported, dt):
        """Check the rate vector and its integral separately at each level."""
        for c, unit in UNITS.items():
            q = checked(reported["rate_sm3_s"][c])
            self.require(q >= 0., f"negative {c} rate at {key}")
            scale = max(unit / DAY, abs(expected[c]))
            self.pair(row, c + "_sm3_s", expected[c], q, "relative_rate", scale)
            amount = reported["volume_sm3"][c]
            self.pair(row, c + "_sm3", dt*expected[c], amount, "relative_volume", dt*scale)
            self.check("relative_transfer", (amount - dt*q)/(dt*scale))

    def wells(self, wells, grid, period, r, d):
        """Audit signs, connection identities, control activity, and internal sums."""
        self.require(set(d["wells"]) == set(wells), "well IDs differ")
        producers = {k for k, w in wells.items() if not w.injector}
        for key in ("rates_sm3_s", "modes", "pressure_residual_pa", "bhp_pa", "restriction_pa"):
            self.require(set(d[key]) == producers, f"{key} does not address exactly the producers")
        heads = r.get("heads", dict.fromkeys(range(1, len(grid["tanks"]) + 1), 0.))
        controls = {c["id"]: c for c in period.get("injectors", [])}
        cells = r["reservoir"]["tanks"]
        dt = d["dt_s"]
        net = [zeros() for _ in cells]
        totals = {False: zeros(), True: zeros()}
        for wid, w in wells.items():
            native = d["wells"][wid]
            self.require(native["injector"] is w.injector and native["phase"].lower() == w.phase,
                         f"{wid} role or phase differs")
            completions = native["completions"]
            self.require([p["block"] for p in completions] == list(w.blocks), f"{wid} completions differ")
            if w.injector:
                bhp, allocation = injection(grid, cells, w, controls[wid], heads)
                mode = controls[wid]["control"]
                if mode == "rate" and bhp == controls[wid]["max_bhp_pa"]:
                    mode = "bhp_limit"
            else:
                mode = r["modes"][wid]
                self.require(mode == d["modes"][wid], f"{wid} mode differs")
                bhp = r["bhp_pa"][wid]
                self.check("bhp_pa", d["bhp_pa"][wid] - bhp)
                self.check("bhp_pa", r["restriction_pa"][wid] - d["restriction_pa"][wid])
                self.check("coupling_pa", d["pressure_residual_pa"][wid])
                self.check("coupling_pa", d["bhp_pa"][wid] - d["gathering"]["pressures_pa"][wid]
                           - d["restriction_pa"][wid])
            row = self.row("wells", well=wid, role=w.phase if w.injector else "producer", mode=mode)
            # The isolated reservoir pressure of a prescribed shut well need
            # not equal the static column pressure on the network side.
            if mode == "shut":
                row["tank_bhp_pa"] = ""
                row["native_bhp_pa"] = checked(native["bhp_pa"])
            else:
                self.pair(row, "bhp_pa", bhp, native["bhp_pa"], "bhp_pa")
            expected = []
            for j, perf in enumerate(completions):
                block = perf["block"]
                ref = cells[block - 1]["injection_sm3_s" if w.injector else "production_sm3_s"]
                expected.append(ref)
                obs = self.row("completions", well=wid, block=block)
                self.pair(obs, "head_pa", heads[block], perf["head_pa"], "head_pa")
                self.require(math.isclose(perf["connection_m3"], w.connection, rel_tol=1e-12),
                             f"incorrect well index in {wid}")
                self.stream(obs, f"{wid}/{block}", ref, perf, dt)
                for c, unit in UNITS.items():
                    if w.injector:
                        target = allocation[j] if c == w.phase else 0.
                        self.check("relative_rate", (ref[c] - target)/max(target, unit/DAY))
                    net[block - 1][c] += (1 if w.injector else -1) * perf["volume_sm3"][c]
            self.stream(row, wid, sum_rates(expected), native, dt)
            for c, unit in UNITS.items():
                total = native["rate_sm3_s"][c]
                scale = max(unit/DAY, total)
                self.check("relative_transfer",
                           (sum(p["rate_sm3_s"][c] for p in completions) - total)/scale)
                if not w.injector:
                    self.check("relative_transfer", (d["rates_sm3_s"][wid][c] - total)/scale)
                totals[w.injector][c] += total
        for c, unit in UNITS.items():
            for inj, key in ((False, "production_sm3_s"), (True, "injection_sm3_s")):
                total = totals[inj][c]
                self.check("relative_transfer", (d[key][c] - total)/max(unit/DAY, total))
        return net

    def cells(self, grid, start, previous, r, d, net):
        cells = d["blocks"]
        self.require([s["block"] for s in cells] == list(range(1, len(grid["tanks"]) + 1)),
                     "missing or misordered block")
        dt = d.get("dt_s", 0.)
        for edge in grid["connections"]:
            a, b = (int(edge[key][1:]) - 1 for key in ("from", "to"))
            dz = grid["tanks"][a]["depth_m"] - grid["tanks"][b]["depth_m"]
            rates = face_rate(grid, cells[a], cells[b], dz, edge["transmissibility_m3"])
            for c, q in rates.items():
                net[a][c] -= q * dt
                net[b][c] += q * dt
        amounts = []
        for i, (tank, x, y) in enumerate(zip(grid["tanks"], r["tanks"], cells, strict=True)):
            row = self.row("blocks", block=i+1)
            for k in OBSERVABLES:
                self.pair(row, k, x[k], y[k], "saturation" if k in ("so", "sw", "sg") else k)
            mass = storage(dict(rock=tank["rock"], pvt=grid["pvt"]), y)
            amounts.append(mass)
            for c, unit in UNITS.items():
                scale = max(unit, start[tank["id"]][c], mass[c])
                self.pair(row, c + "_sm3", x["inventory_sm3"][c], mass[c], "relative_inventory", scale)
                balance = (mass[c] - previous[i][c] - net[i][c]) / scale
                row[c + "_step_balance"] = checked(balance)
                self.check("cell_balance", balance)
                self.check("cell_balance", x["step_error_sm3"][c]/scale)
        for c, unit in UNITS.items():
            total = d["inventory_sm3"][c]
            self.check("relative_inventory", (sum(m[c] for m in amounts) - total)/max(unit, total))
        return amounts

    def compare(self, case, grid, wells, tank, native):
        start = initial(grid)
        zeros_by_cell = [zeros() for _ in grid["tanks"]]
        a, b = tank["initial"], native["initial"]
        previous = self.cells(grid, start, list(start.values()), a, b, zeros_by_cell)
        prior = dict(inventory_sm3=b["inventory_sm3"], injected_sm3=zeros(), produced_sm3=zeros())
        exported = zeros()
        periods = [p for p in case["schedule"] for _ in range(p["steps"])]
        for p, r, d in zip(periods, tank["states"], native["states"], strict=True):
            self.n += 1
            dt = p["duration_s"] / p["steps"]
            self.time += dt
            for state in (r, d):
                self.require(state["time_s"] == self.time and state["dt_s"] == dt, "timestep mismatch")
                self.require(state["gathering"]["separator"]["pressure_pa"] == p["separator_pressure_pa"],
                             "wrong separator boundary")
                self.check("coupling_pa", state["gathering"]["max_abs_pressure_error_pa"])
            row = self.row("steps", dt_s=dt, trials=d["trials"], newton_iterations=d["newton_iterations"],
                           linear_iterations=d["linear_iterations"])
            for key in ("cnv", "material_balance"):
                self.require(d[key] >= 0, "invalid reservoir convergence metric")
                self.check(key, d[key])
                row[key] = d[key]
            net = self.wells(wells, grid, p, r, d)
            end = r["reservoir"]
            previous = self.cells(grid, start, previous, end, d, net)
            for c, unit in UNITS.items():
                ports = d["gathering"]["separator"]
                feed = d["production_sm3_s"][c]
                q = 0.
                for port in UNITS:
                    key = port + "_sm3_s"
                    value = ports[key][c]
                    self.require(value >= 0., f"negative {port} port rate")
                    q += value
                    other = r["gathering"]["separator"][key][c]
                    self.check("relative_rate", (other - value)/max(unit/DAY, other))
                exported[c] += dt*q
                self.check("relative_transfer", (ports["feed_sm3_s"][c]-feed)/max(unit/DAY, feed))
                self.check("relative_transfer", (q-feed)/max(unit/DAY, feed))
                for amount, rate in (("produced_sm3", "production_sm3_s"), ("injected_sm3", "injection_sm3_s")):
                    scale = max(unit, end[amount][c])
                    self.pair(row, c + "_" + amount, end[amount][c], d[amount][c], "relative_volume", scale)
                    self.check("relative_transfer", (d[amount][c] - prior[amount][c] - dt*d[rate][c])/scale)
                prod_scale = max(unit, d["produced_sm3"][c])
                self.pair(row, c + "_exported_sm3", r["exported_sm3"][c], d["exported_sm3"][c],
                          "relative_volume", prod_scale)
                self.check("relative_transfer", d["transfer_error_sm3"][c]/prod_scale)
                self.check("relative_transfer", (exported[c] - d["produced_sm3"][c])/prod_scale)
                self.check("relative_transfer", (exported[c] - d["exported_sm3"][c])/prod_scale)
                scale = max(unit, b["inventory_sm3"][c] + d["injected_sm3"][c])
                self.pair(row, c + "_inventory_sm3", end["inventory_sm3"][c],
                          d["inventory_sm3"][c], "relative_inventory", scale)
                balance = (d["inventory_sm3"][c] - b["inventory_sm3"][c] + exported[c]
                           - d["injected_sm3"][c]) / scale
                interval = (d["inventory_sm3"][c] - prior["inventory_sm3"][c] +
                            dt*(q - d["injection_sm3_s"][c])) / scale
                for metric, key, error in (("field_balance", "balance_error_sm3", balance),
                                           ("step_balance", "step_error_sm3", interval)):
                    self.check(metric, error)
                    self.check(metric, d[key][c]/scale)
                    self.check(metric, end[key][c]/scale)
                    row[c + "_" + metric] = error
            prior = d
        return dict(case=self.name, steps=self.n, passed=not self.where, maxima=self.maxima,
                    worst_steps_outside_limits=self.where,
                    trials=sum(s["trials"] for s in native["states"]))


def benchmark(output, binary, driver, backend="cpu", saved=False):
    tables = {k: [] for k in TABLES}
    results, observations = [], {}
    if saved:
        observations = json.loads((HERE / "results/reference.json").read_text())
        if set(observations) != set(cases.NAMES):
            raise ValueError("incomplete native reference set")
    for name in cases.NAMES:
        case, deck, model, wells = cases.build(name)
        if (case != json.loads((cases.HERE / (name + ".json")).read_text())
                or deck != (cases.HERE / (name + ".DATA")).read_text()):
            raise ValueError("stale native case " + name)
        tank = reference(name, case, model, wells, binary)
        if not saved:
            observations[name] = observe(name, driver, backend)
        native = observations[name]
        if native["backend"] != backend:
            raise ValueError(f"{name}: reference is for backend {native['backend']}, expected {backend}")
        audit = Audit(name, tables)
        result = audit.compare(case, model["reservoir"], wells, tank, native)
        results.append(result)
        print(name, {k: audit.maxima[k] for k in audit.where} or "passed", flush=True)
    summary = dict(backend=backend, source="saved" if saved else "live", limits=LIMITS, cases=results,
                   passed=all(c["passed"] for c in results), rows={k: len(t) for k, t in tables.items()},
                   maxima={k: max(r["maxima"][k] for r in results) for k in LIMITS})
    output.mkdir(parents=True, exist_ok=True)
    for table, rows in tables.items():
        with (output / f"{table}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    if not saved and summary["passed"]:
        (output / "reference.json").write_text(json.dumps(observations, allow_nan=False)+"\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saved", action="store_true", help="use recorded native observations")
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", ROOT / "target/release/rumbal"))
    parser.add_argument("--native", default=os.environ.get("RUMBAL_DARCY_BIN", ROOT / "target/release/rumbal-darcy"))
    parser.add_argument("--backend", choices=("cpu", "cuda"), default=os.environ.get("RUMBAL_BACKEND", "cpu"))
    parser.add_argument("--output", type=Path, default=ROOT / "target/native-results")
    args = parser.parse_args()
    result = benchmark(args.output, args.rumbal, args.native, args.backend, args.saved)
    if not result["passed"]:
        raise SystemExit("native comparison outside tolerances")


if __name__ == "__main__":
    main()
