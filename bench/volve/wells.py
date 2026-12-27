"""Condition flowing gauge pressure on recorded rates, keeping later gauges out of fitting."""

from collections import Counter, defaultdict
from math import fsum
from statistics import fmean

import rumbal

from .field import COMPONENTS, errors
from .reference import BAR

# WELSPECS pressure-reference depths used as approximate vertical rises only.
RISE_M = {"15/9-F-12": 2705., "15/9-F-14": 2476.1}


def screen(r):
    if not r.producer:
        return "injector"
    if r.hours is None or not 20 <= r.hours <= 25:
        return "hours"
    if any(getattr(r, k) is None or getattr(r, k) < 0 for k in COMPONENTS):
        return "incomplete_or_negative_volumes"
    if r.oil + r.water <= 0:
        return "no_liquid"
    if not r.dhp or r.dhp < 0:
        return "no_downhole_pressure"
    if not r.whp or r.whp < 0:
        return "no_wellhead_pressure"
    return "included"


def observations(rows, trajectory):
    pressure = {s["date"]: (s["adjusted_bar"]+t["adjusted_bar"])/2
                for s, t in zip(trajectory, trajectory[1:])}
    wells = defaultdict(list)
    counts = defaultdict(Counter)
    for r in sorted(rows, key=lambda row: row.date):
        reason = screen(r)
        counts[r.well][reason] += 1
        if reason != "included":
            continue
        rates = {k: 24*getattr(r, k)/r.hours for k in COMPONENTS}
        liquid = rates["oil"] + rates["water"]
        stamp = r.date.isoformat()
        # Positive F-12 readings end on 2010-10-11. Use an earlier cutoff.
        cutoff = 2010 if r.well == "15/9-F-12" else 2015
        wells[r.well].append(dict(date=stamp, well=r.well, holdout=r.date.year >= cutoff,
                                  observed_bar=r.dhp, wellhead_bar=r.whp, tank_bar=pressure[stamp],
                                  liquid_sm3_day=liquid, water_cut=rates["water"]/liquid,
                                  **{f"{k}_sm3_day": v for k, v in rates.items()}))
    return dict(wells), dict(counts)


def regression(x, y, z=None):
    """Fit y=a+bx+cz by centering and checking interior and both nonnegative slope faces."""
    if z is None:
        z = [0.] * len(x)
    mx, my, mz = map(fmean, (x, y, z))
    centered = [(u-mx, v-my, w-mz) for u, v, w in zip(x, y, z)]
    xx = fsum(u*u for u, _, _ in centered)
    zz = fsum(w*w for _, _, w in centered)
    xz = fsum(u*w for u, _, w in centered)
    xy = fsum(u*v for u, v, _ in centered)
    zy = fsum(w*v for _, v, w in centered)
    candidates = [(0., 0.)]
    if xx:
        candidates.append((xy/xx, 0.))
    if zz:
        candidates.append((0., zy/zz))
    det = xx*zz - xz*xz
    if det > 1e-12*xx*zz:
        candidates.append(((xy*zz-zy*xz)/det, (zy*xx-xy*xz)/det))
    feasible = [(b, c) for b, c in candidates if min(b, c) >= 0]
    b, c = min(feasible, key=lambda t: fsum((v-t[0]*u-t[1]*w)**2 for u, v, w in centered))
    return my-b*mx-c*mz, b, c


def fit(rows):
    fit_rows = [r for r in rows if not r["holdout"]]
    if len(fit_rows) < 3:
        raise ValueError("Insufficient earlier flowing observations")
    q = [r["liquid_sm3_day"]/1000 for r in fit_rows]
    offset, slope, _ = regression(q, [r["tank_bar"]-r["observed_bar"] for r in fit_rows])
    base, head, loss = regression([r["water_cut"] for r in fit_rows],
                                  [r["observed_bar"]-r["wellhead_bar"] for r in fit_rows],
                                  [v*v for v in q])
    return dict(offset=offset, drawdown=slope, base=base, water_head=head, friction=loss,
                mean_bar=fmean(r["observed_bar"] for r in fit_rows),
                mean_drop=fmean(r["observed_bar"]-r["wellhead_bar"] for r in fit_rows))


def predict(r, params):
    q = r["liquid_sm3_day"]/1000
    return dict(drawdown_bar=r["tank_bar"]-params["offset"]-params["drawdown"]*q,
                tubing_bar=r["wellhead_bar"]+params["base"]+params["water_head"]*r["water_cut"]
                           +params["friction"]*q*q,
                fixed_drop_bar=r["wellhead_bar"]+params["mean_drop"], mean_bar=params["mean_bar"])


def lift_case(r, pvt):
    # Low-pressure sensitivity extension at constant p*Bg, only for the tubing model.
    gas = pvt["gas"]["points"]
    low = dict(gas[0], pressure_pa=BAR, b=gas[0]["b"]*gas[0]["pressure_pa"]/BAR)
    fluid = dict(min_pressure_pa=BAR, max_pressure_pa=500*BAR,
                 pvt=dict(pvt, gas=dict(model="dry", points=[low, *gas])),
                 density_kg_m3=dict(oil=882., gas=1.09956, water=1101.3))
    height = RISE_M[r["well"]]
    return dict(kind="multiphase_lift", schema_version=1, fluid=fluid,
                pipe=dict(length_m=height, rise_m=height, diameter_m=.150, roughness_m=45e-6,
                          segments=32, static_density_kg_m3=1000.),
                rate_sm3_s={k: r[f"{k}_sm3_day"]/86400 for k in COMPONENTS},
                outlet_pressure_pa=r["wellhead_bar"]*BAR)


def score(rows):
    result = {k: errors(rows, k, "observed_bar")
              for k in ("drawdown_bar", "tubing_bar", "fixed_drop_bar", "mean_bar")}
    successful = [r for r in rows if r.get("lift_bar") is not None]
    if successful:
        result["lift_bar"] = errors(successful, "lift_bar", "observed_bar")
    return result


def evaluate(rows, trajectory, pvt, binary):
    wells, coverage = observations(rows, trajectory)
    audit = dict(coverage=coverage, by_well={}, failed_traverses=[])
    examples = {}
    for well, series in wells.items():
        params = fit(series)
        for r in series:
            r.update(predict(r, params))
            r["lift_bar"] = r["max_segment_residual_pa"] = None
            if well in RISE_M:
                case = lift_case(r, pvt)
                try:
                    report = rumbal.run(case, binary=binary)
                except rumbal.RumbalError as exc:
                    audit["failed_traverses"].append(dict(well=well, date=r["date"], reason=str(exc)))
                    continue
                r["lift_bar"] = report["inlet_pressure_pa"]/BAR
                r["max_segment_residual_pa"] = report["max_segment_residual_pa"]
                if r["holdout"] and well not in examples:
                    examples[well] = (r["date"], case)
        audit["by_well"][well] = dict(parameters=params,
            fit=score([r for r in series if not r["holdout"]]),
            holdout=score([r for r in series if r["holdout"]]))
    late = [r for series in wells.values() for r in series if r["holdout"]]
    audit["holdout"] = score(late)
    traverses = [r for series in wells.values() for r in series if r["lift_bar"] is not None]
    if not traverses:
        raise ValueError("No successful pressure traverses")
    worst = max(traverses, key=lambda r: abs(r["max_segment_residual_pa"]))
    audit["traverses"] = dict(solved=len(traverses), worst_well=worst["well"],
                              worst_date=worst["date"], residual_pa=worst["max_segment_residual_pa"])
    return wells, audit, examples
