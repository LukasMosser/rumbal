"""Joint Volve history match for pressure, mobility and producer response."""

import argparse
from collections import Counter, defaultdict
from datetime import date, timedelta
from hashlib import sha256
from math import exp, fsum, isfinite, log, sqrt
import os
from pathlib import Path
from statistics import fmean
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))

import rumbal
from . import field, geometry, regions, upscale, wells, workbook
from .__main__ import save_csv, save_json
from .atlas import read, table

DAY = field.DAY
BAR = regions.BAR
GAUGES = {"F12": "15/9-F-12", "F14": "15/9-F-14"}
WI = 3e-11
SCALES = {
    "pressure_bar": 15.0,
    "gauge_bar": 20.0,
    "water_cut": 0.15,
    "water_sm3_day": 1200.0,
    "gas_sm3_day": 80_000.0,
}
FLOOR = 150.0


def gauge_head(tank):
    depth = geometry.profile(GAUGES[tank])["gauge_tvd_m"] - 54.0
    return (3060.0 - depth) * 780.0 * 9.80665 / BAR


def intervals(rows, mapping, dates):
    """Oil or liquid rate targets and water injection use independent half-open calendar bins."""
    by_day = defaultdict(list)
    for r in rows:
        if not dates[0] <= r.date < dates[-1] and any(getattr(r, k) for k in field.STREAMS):
            raise ValueError("Allocation outside history")
        by_day[r.date].append(r)
    result = []
    for start, end in zip(dates, dates[1:]):
        days = (end - start).days
        if days <= 0:
            raise ValueError("Non-increasing report dates")
        groups = {
            k: dict(oil=0.0, gas=0.0, water=0.0, injection=0.0, exposure=0.0, gauges=[])
            for k in regions.GROUPS
            if k != "Water"
        }
        for i in range(days):
            for r in by_day[start + timedelta(days=i)]:
                key = mapping[r.well, r.producer]
                g = groups[key]
                if r.producer:
                    for k in field.COMPONENTS:
                        g[k] += (getattr(r, k) or 0.0) / days
                    g["exposure"] += (r.hours or 0.0) / (24.0 * days)
                    if r.well == GAUGES.get(key) and wells.screen(r) == "included":
                        g["gauges"].append(r.dhp)
                else:
                    g["injection"] += (r.injection or 0.0) * field.factor(r.date) / days
        for g in groups.values():
            if min(g[k] for k in field.STREAMS) < 0 or (g["oil"] and g["exposure"] <= 0):
                raise ValueError("Check group allocation and operating hours")
            if not g["oil"] and (g["water"] or g["gas"]):
                raise ValueError("An oil target cannot represent a water-only or gas-only producer")
        result.append(dict(date=end.isoformat(), days=days, groups=groups))
    return result


def load(study, upscaled, xlsx):
    base = read(study / "matched", "rumbal.json")
    base["connections"] = read(upscaled, "connections.json")
    base = upscale.split_storage(base, read(upscaled, "connected_fraction.json"))
    del base["schedule"]
    rows, _ = workbook.load(xlsx)
    assigned = regions.mapping(read(study, "grid-logical.json"))
    stamps = table(study / "field-history.csv")
    regional = table(study / "matched" / "regions.csv")
    dates = [date.fromisoformat(r["date"]) for r in stamps]
    sequence = intervals(rows, assigned, dates)
    by_date = defaultdict(dict)
    for row in regional:
        pressure = by_date[row["date"]]
        if row["tank"] in pressure:
            raise ValueError("Duplicate pressure")
        pressure[row["tank"]] = float(row["reference"])
    if set(by_date) != {r["date"] for r in stamps} or any(
        set(b) != set(regions.GROUPS) for b in by_date.values()
    ):
        raise ValueError("Missing regional pressure")
    offset = by_date[stamps[0]["date"]]
    for step, source in zip(sequence, stamps[1:], strict=True):
        step["pressure"] = dict(by_date[step["date"]], field=float(source["eclipse"]))
    return base, sequence, offset


def edge_name(edge):
    return "T_" + edge["from"] + "_" + edge["to"]


def bounds(base):
    # Parameters are bounded positive multipliers, with one parameter per
    # connected contact. No Northwest well operates in the fitting window.
    limits = {edge_name(e): (0.1, 10.0) for e in base["connections"]}
    limits.update(water_power=(0.55, 2.2), oil_power=(0.35, 1.8), WI_F12=(0.2, 6.0), WI_F14=(0.2, 6.0))
    return limits


def curve(points, water, oil):
    """Endpoint-preserving transform of the Rumbal water-oil table."""
    kw = points[-1]["kr"]
    ko = points[0]["kro"]
    if min(water, oil, kw, ko) <= 0:
        raise ValueError("Positive exponents and mobile endpoints required")
    return [
        dict(s=r["s"], kr=kw * (r["kr"] / kw) ** water, kro=ko * (r["kro"] / ko) ** oil) for r in points
    ]


def model(base, sequence, params, mode="liquid_rate", floor=FLOOR):
    if mode not in ("oil_rate", "liquid_rate"):
        raise ValueError("Unsupported control")
    schedule = []
    for step in sequence:
        controls = []
        for group, r in step["groups"].items():
            c = dict(tank=group)
            if r["oil"]:
                target = r["oil"] + (r["water"] if mode == "liquid_rate" else 0.0)
                c["producer"] = dict(
                    connection_m3=WI * params.get("WI_" + group, 1.0) * r["exposure"],
                    control=dict(type=mode, rate_sm3_s=target / DAY, min_bhp_pa=floor * BAR),
                )
            if r["injection"]:
                c["injection_sm3_s"] = dict(oil=0.0, gas=0.0, water=r["injection"] / DAY)
            if len(c) > 1:
                controls.append(c)
        schedule.append(dict(steps=1, duration_s=step["days"] * DAY, controls=controls))
    edges = [
        dict(e, transmissibility_m3=e["transmissibility_m3"] * params[edge_name(e)])
        for e in base["connections"]
    ]
    kr = base["relperm"]
    wo = curve(kr["water_oil"], params["water_power"], params["oil_power"])
    return dict(base, schedule=schedule, connections=edges, relperm=dict(kr, water_oil=wo))


def observations(sequence):
    # Do not score the target or injection. Oil and water errors are dependent under liquid control.
    for i, step in enumerate(sequence):
        for name, pressure in step["pressure"].items():
            yield i, name, "pressure_bar", pressure
        for name, g in step["groups"].items():
            if g["oil"] == 0.0:
                continue
            yield i, name, "water_sm3_day", g["water"]
            yield i, name, "gas_sm3_day", g["gas"]
            yield i, name, "water_cut", g["water"] / (g["water"] + g["oil"])
            if g["gauges"]:
                yield i, name, "gauge_bar", fmean(g["gauges"])


def predictions(sequence, report, offset):
    result, elapsed = {}, 0
    for i, (step, state) in enumerate(zip(sequence, report["states"][1:], strict=True)):
        elapsed += step["days"] * DAY
        if state["time_s"] != elapsed:
            raise ValueError("Misaligned time grid")
        avg, regional = upscale.aggregate(state["tanks"], offset)
        result[i, "field", "pressure_bar"] = avg
        for k, tank in regional.items():
            result[i, k, "pressure_bar"] = tank["pressure"]
        for cell in state["tanks"]:
            k = cell["id"]
            if k not in step["groups"] or not step["groups"][k]["oil"]:
                continue
            rates = cell["production_sm3_s"]
            liquid = rates["oil"] + rates["water"]
            if liquid <= 0:
                raise ValueError("No drawable liquid for an active group")
            result[i, k, "water_sm3_day"] = rates["water"] * DAY
            result[i, k, "gas_sm3_day"] = rates["gas"] * DAY
            result[i, k, "water_cut"] = rates["water"] / liquid
            if k in GAUGES:
                result[i, k, "gauge_bar"] = cell["bhp_pa"] / BAR - gauge_head(k)
    return result


def train(sequence):
    part = [s for s in sequence if s["date"] < regions.CUTOFF]
    if not part or len(part) == len(sequence) or part != sequence[: len(part)]:
        raise ValueError("Need ordered calibration and evaluation periods")
    return part


def weights(obs):
    counts = Counter(metric for _, _, metric, _ in obs)
    return [1.0 / (SCALES[m] * sqrt(counts[m])) for _, _, m, _ in obs]


def residuals(obs, weight, predicted):
    return [(predicted[i, k, m] - y) * w for (i, k, m, y), w in zip(obs, weight, strict=True)]


def fit(base, sequence, offset, binary, mode="liquid_rate", max_nfev=28):
    from scipy.optimize import least_squares
    import numpy as np

    prefix = train(sequence)
    obs = list(observations(prefix))
    weight = weights(obs)
    limits = bounds(base)
    trace = []

    def unpack(x):
        return dict(zip(limits, map(exp, x), strict=True))

    def objective(x):
        params = unpack(x)
        try:
            result = rumbal.run(model(base, prefix, params, mode), binary=binary)
            predicted = predictions(prefix, result, offset)
        except (rumbal.RumbalError, ValueError) as e:
            trace.append(dict(**params, failure=str(e)))
            return np.full(len(obs) + len(params), 1e3)
        data = residuals(obs, weight, predicted)
        regularization = [v * 0.10 for v in x]
        cost = fsum(r * r for r in data + regularization)
        trace.append(dict(**params, objective=cost))
        return np.array(data + regularization)

    low, high = (np.log(a) for a in zip(*limits.values()))
    candidates = []
    for start in ({}, dict(water_power=1.25, oil_power=0.8)):
        x0 = [log(start.get(k, 1.0)) for k in limits]
        solved = least_squares(
            objective,
            x0,
            bounds=(low, high),
            max_nfev=max_nfev,
            diff_step=1e-4,
            ftol=1e-6,
            gtol=1e-6,
            xtol=1e-6,
        )
        candidates.append(
            dict(
                parameters=unpack(solved.x),
                objective=2.0 * solved.cost,
                success=bool(solved.success),
                reason=solved.message,
                nfev=solved.nfev,
            )
        )
    best = min(candidates, key=lambda c: c["objective"])
    return best["parameters"], dict(search=candidates, trials=trace)


def analyze(series):
    result = {}
    for period in ("early", "late"):
        scored = [s for s in series if s["period"] == period]
        metrics = {}
        for key in ("baseline", "paired_fitted", "fitted"):
            # A failed baseline contributes only its valid prefix to the paired comparison.
            current = [s for s in scored if s["baseline"] is not None or key == "fitted"]
            col = "fitted" if key == "paired_fitted" else key
            stats = {}
            for metric in SCALES:
                pairs = [s for s in current if s["metric"] == metric]
                for tank in ["all", "field", *regions.GROUPS]:
                    rows = [s for s in pairs if tank == "all" or tank == s["tank"]]
                    if not rows:
                        continue
                    worst = max(rows, key=lambda r: abs(r[col] - r["observed"]))
                    errors = [s[col] - s["observed"] for s in rows]
                    stats[metric + "." + tank] = dict(
                        n=len(rows),
                        mae=fmean(map(abs, errors)),
                        bias=fmean(errors),
                        rmse=sqrt(fmean(e * e for e in errors)),
                        worst=worst[col] - worst["observed"],
                        date=worst["date"],
                        tank=worst["tank"],
                    )
            metrics[key] = stats
        result[period] = metrics
    return result


def diagnostics(sequence, report, mode):
    """Independent field ledger, targeting shortfalls and observable liquid PI."""
    states = report["states"]
    initial = states[0]["inventory_sm3"]
    ledger = {k: [] for k in field.COMPONENTS}
    controls, amounts = [], dict.fromkeys(field.COMPONENTS, 0.0)
    for step, state in zip(sequence, states[1:], strict=True):
        dt = step["days"] * DAY
        for c in ledger:
            amount = fsum(
                (t["production_sm3_s"][c] - t["injection_sm3_s"][c]) * dt for t in state["tanks"]
            )
            amounts[c] += amount
            gap = state["inventory_sm3"][c] + amounts[c] - initial[c]
            if not isfinite(gap) or abs(gap) > 1e-10 * initial[c]:
                raise ValueError("Field ledger mismatch")
            ledger[c].append(dict(date=step["date"], signed_sm3=gap))
        for t in state["tanks"]:
            k = t["id"]
            if k not in step["groups"]:
                continue
            g = step["groups"][k]
            if not g["oil"]:
                continue
            dp = (t["pressure_pa"] - t["bhp_pa"]) / BAR
            q = {c: t["production_sm3_s"][c] * DAY for c in field.COMPONENTS}
            liquid = q["oil"] + q["water"]
            target = g["oil"] + (g["water"] if mode == "liquid_rate" else 0.0)
            actual = liquid if mode == "liquid_rate" else q["oil"]
            error = actual - target
            if t["active_control"] == mode and abs(error) > 1e-9 * target:
                raise ValueError("Producer rate differs from its active target")
            controls.append(
                dict(
                    date=step["date"],
                    tank=k,
                    days=step["days"],
                    control=t["active_control"],
                    target_sm3_day=target,
                    achieved_sm3_day=actual,
                    exposure=g["exposure"],
                    gauge_days=len(g["gauges"]),
                    bhp_bar=t["bhp_pa"] / BAR,
                    pressure_at_datum_bar=t["pressure_pa"] / BAR,
                    pi_liquid_sm3_day_bar=liquid / (g["exposure"] * dp) if dp > 0 else None,
                    **{c + "_sm3_day": v for c, v in q.items()},
                )
            )
    worst = {c: max(l, key=lambda e: abs(e["signed_sm3"])) for c, l in ledger.items()}
    summary = dict(
        intervals=len(sequence),
        end=sequence[-1]["date"],
        cumulative_field_balance=worst,
        active_controls=dict(Counter(row["control"] for row in controls)),
        produced_sm3=states[-1]["produced_sm3"],
        injected_sm3=states[-1]["injected_sm3"],
    )
    return controls, summary


def sensitivities(base, sequence, offset, binary, mode, params):
    """One-at-a-time changes at the fitted point. Do not reuse the later targets."""
    from numpy.linalg import svd
    import numpy as np

    prefix = train(sequence)
    obs = list(observations(prefix))
    scales = weights(obs)
    limits = bounds(base)

    def evaluate(p):
        report = rumbal.run(model(base, prefix, p, mode), binary=binary)
        return np.array(residuals(obs, scales, predictions(prefix, report, offset)))

    r0 = evaluate(params)
    log_delta = log(1.1)
    changes, columns = [], []
    for name, val in params.items():
        low, high = limits[name]
        pair = [(log(val), r0)]
        for direction in (-1, 1):
            v = min(high, max(low, val * exp(direction * log_delta)))
            if abs(v / val - 1) < 1e-6:
                continue
            row = dict(name=name, multiplier=v / val, value=v)
            try:
                residual = evaluate(dict(params, **{name: v}))
                row["score"] = float(residual @ residual)
                pair.append((log(v), residual))
            except (rumbal.RumbalError, ValueError) as exc:
                row["failure"] = str(exc)
            changes.append(row)
        pair.sort(key=lambda t: t[0])
        if len(pair) > 1:
            columns.append((pair[-1][1] - pair[0][1]) / (pair[-1][0] - pair[0][0]))
    singular = svd(np.column_stack(columns), compute_uv=False).tolist() if columns else []
    return dict(
        unpenalized=float(r0 @ r0),
        perturbations=changes,
        singular_values=singular,
        mapped_parameters=len(columns),
    )


def solve(base, sequence, offset, binary, mode, output):
    output.mkdir(exist_ok=True, parents=True)
    params, logbook = fit(base, sequence, offset, binary, mode)
    fitted = model(base, sequence, params, mode)
    baseline = model(base, sequence, dict.fromkeys(params, 1.0), mode)
    save_json(output / "search.json", logbook)
    save_json(output / "baseline.json", baseline)
    save_json(output / "fitted.json", fitted)
    final = rumbal.run(fitted, binary=binary)
    new = predictions(sequence, final, offset)
    controls, run = diagnostics(sequence, final, mode)
    save_csv(output / "controls.csv", controls)
    old_sequence = sequence
    failure = None
    try:
        original = rumbal.run(baseline, binary=binary)
    except rumbal.RumbalError as exc:
        # The caller receives no partial report. Explicitly rerun the accepted prefix.
        import re

        period = re.match(r"period (\d+), step 1:", str(exc))
        if not period or int(period[1]) <= len(train(sequence)):
            raise
        n = int(period[1]) - 1
        failure = dict(step=n + 1, date=sequence[n]["date"], reason=str(exc))
        partial = dict(baseline, schedule=baseline["schedule"][:n])
        save_json(output / "baseline-prefix.json", partial)
        original = rumbal.run(partial, binary=binary)
        old_sequence = sequence[:n]
    old = predictions(old_sequence, original, offset)
    original_controls, baseline_run = diagnostics(old_sequence, original, mode)
    save_csv(output / "baseline-controls.csv", original_controls)
    series = [
        dict(
            date=sequence[i]["date"],
            tank=k,
            period="early" if sequence[i]["date"] < regions.CUTOFF else "late",
            metric=m,
            observed=y,
            baseline=old.get((i, k, m)),
            fitted=new[i, k, m],
        )
        for i, k, m, y in observations(sequence)
    ]
    save_csv(output / "series.csv", series)
    summary = dict(
        mode=mode,
        cutoff=regions.CUTOFF,
        intervals_used_for_fit=len(train(sequence)),
        bounds=bounds(base),
        parameters=params,
        scales=SCALES,
        floor_bar=FLOOR,
        baseline=baseline_run,
        baseline_failure=failure,
        fitted=run,
        sensitivity=sensitivities(base, sequence, offset, binary, mode, params),
        scores=analyze(series),
        search=logbook["search"],
        failed_trials=sum("failure" in t for t in logbook["trials"]),
    )
    save_json(output / "summary.json", summary)
    print(mode, "controls", run["active_controls"], "baseline failure", failure, flush=True)
    for period in ("early", "late"):
        scores = summary["scores"][period]["fitted"]
        print(
            period,
            {
                k: round(v["mae"], 4)
                for k, v in scores.items()
                if k.endswith(".all") or k == "pressure_bar.field"
            },
            flush=True,
        )


def main():
    import numpy
    import scipy

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=ROOT / "output/volve-connected")
    parser.add_argument("--upscaled", type=Path, default=ROOT / "output/volve-upscale")
    parser.add_argument("--xlsx", type=Path, default=ROOT / "target/volve/production.xlsx")
    parser.add_argument("--output", type=Path, default=ROOT / "output/volve-joint")
    exe = "rumbal.exe" if os.name == "nt" else "rumbal"
    parser.add_argument(
        "--binary", type=Path, default=os.environ.get("RUMBAL_BIN", ROOT / "target/release" / exe)
    )
    args = parser.parse_args()
    base, sequence, offset = load(args.study, args.upscaled, args.xlsx)
    inputs = [
        args.xlsx,
        args.binary,
        args.study / "matched" / "rumbal.json",
        args.study / "matched" / "regions.csv",
        args.study / "field-history.csv",
        args.study / "grid-logical.json",
        args.upscaled / "connections.json",
        args.upscaled / "connected_fraction.json",
    ]
    args.output.mkdir(parents=True, exist_ok=True)
    save_json(
        args.output / "inputs.json",
        dict(
            sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in inputs},
            scipy=scipy.__version__,
            numpy=numpy.__version__,
            python=sys.version.split()[0],
        ),
    )
    solve(base, sequence, offset, args.binary, "liquid_rate", args.output)
    solve(base, sequence, offset, args.binary, "oil_rate", args.output / "oil")


if __name__ == "__main__":
    main()
