"""Volve production gauge geometry and March 2009 pressure steps.

Transcribed from Equinor daily reports via a pinned WITSML conversion.
See geometry.md for datums, data credits, source dates and assumptions.
"""

from bisect import bisect_left
from hashlib import sha256
from pathlib import Path
import re

DDR_URL = ("https://huggingface.co/datasets/bengsoon/volve_daily_drilling_report/resolve/"
           "f0cbe11bfebb23f007b57a52cb903d9075db777c/data/all-00000-of-00001.parquet")
DDR_SHA256 = "e4aec121079ad17cd2d3913646dd7d240e3a75d189458ce66ab3bf2af6ed2f56"

# PLT correlations to the permanent downhole gauges. Common depth datum at
# the rig. The surface pressure port location remains uncertain.
GAUGE_MD = {"15/9-F-12": 2929., "15/9-F-14": 2547.5}
TUBE_ID_M = (7 - 2 * .408) * .0254  # nominal 7 in 29 lb/ft, assumed weight for F-12

# Selected surveyStation knots (measured depth, true vertical depth) in m.
# Only the two stations bracketing each gauge enter its TVD interpolation.
SURVEY = {
    "15/9-F-12": (
        (141.7, 141.7), (432.6, 432.6), (754.7, 752.8), (998.2, 989.9),
        (1344.7, 1321.1), (1648.4, 1605.4), (1970.3, 1900.6), (2253.1, 2174.1),
        (2454.3, 2370.4), (2617.9, 2523.2), (2779.3, 2657.), (2860., 2713.5),
        (2900.5, 2739.1), (2939.7, 2762.8), (3060.6, 2832.6), (3172.5, 2898.3),
        (3337.6, 2996.5), (3495.5, 3091.8),
    ),
    "15/9-F-14": (
        (196.8, 196.8), (500.5, 500.1), (944.5, 944.), (1337.3, 1336.8),
        (1662.1, 1661.6), (1903.1, 1902.6), (2186.3, 2185.7), (2307.3, 2305.4),
        (2424.3, 2419.8), (2505.1, 2496.6), (2545.5, 2533.9), (2586., 2569.9),
        (2707., 2669.), (2870.9, 2791.2), (2991.5, 2856.6), (3153.5, 2913.3),
        (3273.3, 2936.6), (3395.9, 2968.1), (3514.8, 3015.2), (3638.1, 3086.3),
        (3729.9, 3145.8),
    ),
}

# Local activity start (ISO, UTC+1), reported rate in Sm³/d and pressure
# at the gauge in bar. The report leaves rate phase and pressure basis open.
STEPS = {
    "15/9-F-12": (("2009-03-15T16:30", 4500., 276.6),
                  ("2009-03-16T02:15", 3000., 283.7),
                  ("2009-03-16T06:00", 1500., 290.2)),
    "15/9-F-14": (("2009-03-10T00:45", 1600., 283.),
                  ("2009-03-10T10:00", 3000., 273.),
                  ("2009-03-11T01:45", 4250., 267.5)),
}


def profile(well, *, wellhead_md_m=20.):
    """Return an equivalent uniform pipe from gauge to near-surface pressure port."""
    path = SURVEY[well]
    if not 0 <= wellhead_md_m <= path[0][0]:
        raise ValueError("Pressure port must be in the near-surface vertical interval")
    gauge = GAUGE_MD[well]
    i = bisect_left(path, (gauge,))
    (m0, z0), (m1, z1) = path[i-1:i+1]
    depth = z0 + (gauge-m0)*(z1-z0)/(m1-m0)
    return dict(gauge_md_m=gauge, gauge_tvd_m=depth, wellhead_md_m=wellhead_md_m,
                length_m=gauge-wellhead_md_m, rise_m=depth-wellhead_md_m,
                diameter_m=TUBE_ID_M, survey=[(0., 0.), *path])


def lift_case(r, pvt, *, wellhead_md_m=20.):
    """Isolate geometry effects by retaining the earlier fluid, roughness and rates."""
    from .wells import lift_case as baseline

    shape = profile(r["well"], wellhead_md_m=wellhead_md_m)
    case = baseline(r, pvt)
    case["pipe"].update({k: shape[k] for k in ("length_m", "rise_m", "diameter_m")})
    return case


def rate_test(well):
    """Check the middle step against a line through the low and high rates."""
    low, mid, high = sorted(STEPS[well], key=lambda x: x[1])
    pi = (high[1]-low[1]) / (low[2]-high[2])
    p0 = low[2] + low[1]/pi
    points = [dict(date=t[:10], start_local=t, rate_sm3_day=q, pressure_bar=p,
                   predicted_bar=p0-q/pi, holdout=q == mid[1])
              for t, q, p in (low, mid, high)]
    return dict(points=points, apparent_pi_sm3_day_bar=pi, intercept_bar=p0,
                middle_error_bar=points[1]["predicted_bar"]-mid[2])


def verify_drilling_reports(path):
    """Audit the transcription against a local copy of the pinned DDR conversion."""
    if sha256(Path(path).read_bytes()).hexdigest() != DDR_SHA256:
        raise ValueError("Unexpected drilling report SHA-256")
    import duckdb  # Optional, used only to read the original Parquet file.

    reports = duckdb.read_parquet(str(path)).project("nameWellbore, surveyStation, activity")
    stations = {w: set() for w in SURVEY}
    comments = {}
    for raw_well, survey, activities in reports.fetchall():
        well = raw_well.removeprefix("NO ")
        if well not in SURVEY:
            continue
        stations[well].update((float(s["md"]), float(s["tvd"])) for s in survey or [])
        for record in activities or []:
            comments[well, record["dTimStart"][:16]] = (record["comments"] or "").replace(",", ".")
    for well, knots in SURVEY.items():
        missing = set(knots) - stations[well]
        if missing:
            raise ValueError(f"{well} survey pairs missing from reports {missing}")
        gauge_time, tubing_time, tubing = {
            "15/9-F-12": ("2009-03-15T09:00", "2008-01-24T21:00", '7" tubing joint'),
            "15/9-F-14": ("2009-03-11T10:00", "2008-06-23T04:00", '7" 29# S13%Cr110 tubing'),
        }[well]
        gauge = comments[well, gauge_time]
        depth = re.search(r"to ([0-9.]+) m MD", gauge)
        if not depth or float(depth[1]) != GAUGE_MD[well] or "DHPG" not in gauge:
            raise ValueError(f"{well} gauge station transcription mismatch")
        if tubing not in comments[well, tubing_time]:
            raise ValueError(f"{well} tubing transcription mismatch")
        for start, rate, pressure in STEPS[well]:
            step = comments[well, start]
            q = re.search(r"([0-9.]+) Sm3/d", step)
            p = re.search(r"FBHP.*?of ~?([0-9.]+) bar at DHPG", step)
            if not q or not p or (float(q[1]), float(p[1])) != (rate, pressure):
                raise ValueError(f"{well} step transcription mismatch on {start}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=verify_drilling_reports.__doc__)
    parser.add_argument("parquet", type=Path)
    verify_drilling_reports(parser.parse_args().parquet)
    print("Verified the Volve survey knots, gauge stations, tubing descriptions and rate steps.")
