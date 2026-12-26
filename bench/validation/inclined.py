"""Reproduce air/water drift-velocity and pressure-gradient screens.

Ando, Muzzo and Lima (2021), Tables 1 and 4, for measured Froude numbers.
https://www.sistema.abcm.org.br/articleFiles/download/32212
Ohnuki and Akimoto (2000) via vertical.py for pressure gradients.
See docs/validation-data.md for the operating conditions and limits.
"""
import argparse
import csv
import io
import math
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if __name__ == "__main__":
    sys.path[:0] = [str(ROOT), str(ROOT / "python")]

from bench.validation import vertical
from rumbal import run

# Angles in degrees above horizontal and experimental Fr, uncorrected.
TAYLOR = {
    "ando2021": ((90, 0.344), (45, 0.491)),
    "gomez_bueno2010": ((90, 0.356), (75, 0.413), (60, 0.460), (45, 0.492),
                        (30, 0.493), (15, 0.464), (5, 0.436)),
}
DIAMETER_M = 0.0254
C0 = 1.2


def drift_froude(binary, degrees):
    """Extract the zero-flux intercept of u_g(j) using two finite probes.

    Rumbal returns static head for zero flux. These probes exercise the actual
    local mixed-flow velocity law. Their pressures are not measurements.
    """
    area = math.pi * DIAMETER_M**2 / 4
    speeds = []
    for j in (0.1, 0.2):
        case = vertical.lift(0, 0, None)
        case["rate_sm3_s"].update(gas=0.1*j*area, water=0.9*j*area)
        case["pipe"].update(
            diameter_m=DIAMETER_M, rise_m=2*math.sin(math.radians(degrees)),
            inclined_drift=dict(model="taylor_bubble", distribution=C0),
        )
        report = run(case, binary=binary)
        speeds.append(report["profile"][-1]["velocity_m_s"]["gas"])
    if not math.isclose(speeds[1] - speeds[0], 0.1*C0, abs_tol=1e-12, rel_tol=0):
        raise ValueError("unexpected gas velocity slope")
    return (2*speeds[0] - speeds[1]) / math.sqrt(9.80665*DIAMETER_M)


def observations(binary):
    for source, rows in TAYLOR.items():
        for degrees, measured in rows:
            yield source, "taylor_bubble", degrees, "", "", "Fr", measured, drift_froude(binary, degrees)
    for jg, jw, measured in vertical.OBSERVATIONS:
        case = vertical.lift(jg, jw, None)
        case["pipe"]["inclined_drift"] = dict(
            model="bubbly", distribution=C0, surface_tension_n_m=0.071
        )
        yield ("ohnuki2000", "bubbly", 90, jg, jw, "kPa/m", measured, vertical.gradient(binary, case))


def calculate(binary):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["experiment", "model", "degrees", "air_m_s", "water_m_s", "units",
                     "measured", "predicted", "error", "error_percent"])
    errors = {}
    for source, model, degrees, jg, jw, unit, measured, prediction in observations(binary):
        if not (math.isfinite(prediction) and prediction > 0):
            raise ValueError("nonphysical prediction")
        delta = prediction - measured
        errors.setdefault((source, unit), []).append(delta)
        writer.writerow([source, model, degrees, jg, jw, unit, f"{measured:.3f}",
                         f"{prediction:.6f}", f"{delta:.6f}", f"{100*delta/measured:.4f}"])
    for (source, unit), values in errors.items():
        n = len(values)
        print(f"{source} n={n} bias {sum(values)/n:+.4f}, "
              f"MAE {sum(map(abs, values))/n:.4f}, worst {max(map(abs, values)):.4f} {unit}")
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", ROOT / "target/release/rumbal"))
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="compare recorded predictions and errors")
    action.add_argument("--output", type=Path, default=ROOT / "target/inclined.csv")
    args = parser.parse_args()
    data = calculate(args.rumbal)
    if args.check:
        if data != (HERE / "inclined.csv").read_text():
            raise SystemExit("inclined drift results changed, review equations and observations")
    else:
        args.output.parent.mkdir(exist_ok=True, parents=True)
        args.output.write_text(data)


if __name__ == "__main__":
    main()
