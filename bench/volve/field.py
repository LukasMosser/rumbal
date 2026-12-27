"""Reduce the 2016 Volve model to a uniform live-oil tank and replay three histories."""

from datetime import date, timedelta
from math import fsum, isclose, sqrt

import rumbal

from . import reference as ref

DAY = 86_400
COMPONENTS = ("oil", "water", "gas")
STREAMS = (*COMPONENTS, "injection")
INITIAL = dict(oil=ref.OIL, water=ref.WATER, gas=ref.GAS)

# Active WEFAC records for both water injectors in the 2016 schedule.
# These are historical simulator adjustments, not meter corrections.
WEFAC = (("2007-12-31", .96), ("2010-09-07", 1.01), ("2011-04-25", .99),
         ("2012-02-29", .98), ("2012-08-17", .99), ("2013-06-13", 1.01))


def factor(stamp):
    return next(value for start, value in reversed(WEFAC) if stamp.isoformat() >= start)


def daily(rows, start, stop):
    """Calendar controls over [start, stop). Missing allocations add no transfer."""
    volumes = {start + timedelta(days=i): dict.fromkeys(STREAMS, 0.)
               for i in range((stop - start).days)}
    for row in rows:
        for name in STREAMS:
            value = getattr(row, name)
            if value:
                if row.date not in volumes:
                    raise ValueError(f"Transfer outside simulated dates on {row.date}")
                if (name == "injection") == row.producer:
                    raise ValueError(f"Unexpected {name} on {row.date} for {row.well}")
                volumes[row.date][name] += value
    return volumes


def period(days, oil, water, gas, injection=0.):
    """Negative allocated water is a credit, distinct from metered injection."""
    if days <= 0 or min(oil, gas, injection) < 0:
        raise ValueError("Invalid duration or transfer")
    seconds = days * DAY
    return dict(duration_s=seconds, steps=1,
                withdrawal_sm3_s=dict(oil=oil/seconds, water=max(water, 0.)/seconds, gas=gas/seconds),
                injection_sm3_s=dict(oil=0., water=(injection-min(water, 0.))/seconds, gas=0.))


def tank(pvt, binary):
    """Invert Rumbal's storage coefficients using one unit of reference pore volume."""
    case = dict(schema_version=1, kind="black_oil", min_pressure_pa=50*ref.BAR,
                max_pressure_pa=500*ref.BAR, pvt=pvt,
                rock=dict(reference_pressure_pa=329*ref.BAR, pore_volume_m3=1.,
                          compressibility_pa_inv=2e-5/ref.BAR),
                initial=dict(pressure_pa=ref.P0*ref.BAR, rs=ref.GAS/ref.OIL, rv=0., sw=0.5, sg=0.),
                schedule=[period(1, 0, 0, 0)])
    unit = rumbal.run(case, binary=binary)["states"][0]["inventory_sm3"]
    oil_volume = 0.5 * ref.OIL / unit["oil"]
    water_volume = 0.5 * ref.WATER / unit["water"]
    case["rock"]["pore_volume_m3"] = oil_volume + water_volume
    case["initial"]["sw"] = water_volume / (oil_volume + water_volume)
    return case


def errors(rows, predicted, observed):
    """Equal weight per observation, signed errors are model minus reference."""
    if not rows:
        raise ValueError("No observations to score")
    residuals = [r[predicted]-r[observed] for r in rows]
    worst = max(range(len(rows)), key=lambda i: abs(residuals[i]))
    n = len(rows)
    location = {"worst_well": rows[worst]["well"]} if "well" in rows[worst] else {}
    return dict(n=n, **location, bias_bar=fsum(residuals)/n, mae_bar=fsum(map(abs, residuals))/n,
                rmse_bar=sqrt(fsum(x*x for x in residuals)/n),
                worst_bar=residuals[worst], worst_date=rows[worst]["date"])


def check_balance(states, dates, transfers):
    """Cross-check storage against source volumes independently of solver accounting."""
    if len(states) != len(dates) or len(transfers) + 1 != len(states):
        raise ValueError("Missing interval in tank report")
    worst = {}
    for c in COMPONENTS:
        net = 0.
        for i, (state, stamp) in enumerate(zip(states, dates)):
            if state["time_s"] != (stamp-dates[0]).days*DAY:
                raise ValueError(f"Unaligned endpoint on {stamp}")
            if i:
                flow = transfers[i-1]
                net += flow[c] - (flow.get("injection", 0.) if c == "water" else 0.)
            reported = state["produced_sm3"][c] - state["injected_sm3"][c]
            if not isclose(reported, net, abs_tol=1e-6, rel_tol=1e-11):
                raise ValueError(f"Unreconciled {c} transfers on {stamp}")
            error = state["inventory_sm3"][c] - INITIAL[c] + net
            if abs(error) > 1e-10 * INITIAL[c]:
                raise ValueError(f"Unbalanced {c} on {stamp} by {error} Sm³")
            if c not in worst or abs(error) > abs(worst[c]["signed_sm3"]):
                worst[c] = dict(signed_sm3=error, date=stamp.isoformat())
    return worst


def simulate(rows, pvt, history, binary):
    dates = [date.fromisoformat(item["date"]) for item in history]
    volumes = daily(rows, dates[0], dates[-1])
    changes = [{k: b[k] - a[k] for k in COMPONENTS} for a, b in zip(history, history[1:])]
    case = tank(pvt, binary)
    case["schedule"] = [period(1, **v) for v in volumes.values()]
    adjusted_volumes = [dict(v, injection=v["injection"]*factor(day)) for day, v in volumes.items()]
    adjusted = dict(case, schedule=[period(1, **v) for v in adjusted_volumes])
    matched = dict(case, schedule=[period((b-a).days, **v)
                                  for a, b, v in zip(dates, dates[1:], changes)])
    report = rumbal.run(case, binary=binary)
    states = report["states"]
    adjusted_states = rumbal.run(adjusted, binary=binary)["states"]
    other = rumbal.run(matched, binary=binary)["states"]
    all_dates = [*volumes, dates[-1]]
    audit = dict(engine=report["engine_version"], days=len(volumes),
                 totals={k: fsum(v[k] for v in volumes.values()) for k in STREAMS},
                 daily_water_credit_sm3=fsum(max(0., -v["water"]) for v in volumes.values()),
                 workbook_balance=check_balance(states, all_dates, list(volumes.values())),
                 adjusted_injection_sm3=fsum(v["injection"] for v in adjusted_volumes),
                 adjusted_balance=check_balance(adjusted_states, all_dates, adjusted_volumes),
                 matched_balance=check_balance(other, dates, changes))
    # A report at midnight includes withdrawals through the previous calendar day.
    field = []
    for i, (stamp, item, alt) in enumerate(zip(dates, history, other)):
        end = (stamp - dates[0]).days
        start = (dates[i-1] - dates[0]).days if i else 0
        rates = {k: fsum(volumes[d][k] for d in all_dates[start:end]) / (end-start)
                 if i else None for k in STREAMS}
        s = states[end]
        field.append(dict(date=item["date"], tank_bar=s["pressure_pa"]/ref.BAR,
                          adjusted_bar=adjusted_states[end]["pressure_pa"]/ref.BAR,
                          matched_bar=alt["pressure_pa"]/ref.BAR, eclipse_bar=item["pressure_bar"],
                          **rates, **{f"net_difference_{k}_sm3":
                                     s["produced_sm3"][k] - s["injected_sm3"][k] - item[k]
                                     for k in COMPONENTS}))
    for key in ("tank_bar", "adjusted_bar", "matched_bar"):
        audit[key] = errors(field[1:], key, "eclipse_bar")
    trajectory = []
    for stamp, s, adj in zip(all_dates, states, adjusted_states):
        trajectory.append(dict(date=stamp.isoformat(), pressure_bar=s["pressure_pa"]/ref.BAR,
                               adjusted_bar=adj["pressure_pa"]/ref.BAR, **volumes.get(stamp, {}),
                               so=s["so"], sw=s["sw"], sg=s["sg"], rs=s["rs"],
                               **{f"{k}_balance_sm3": s["balance_error_sm3"][k]
                                  for k in COMPONENTS}))
    return dict(workbook=case, adjusted=adjusted, matched=matched), trajectory, field, audit
