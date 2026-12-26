"""Screen two lift closures against four published vertical air/water measurements.

Ohnuki and Akimoto (2000), https://doi.org/10.1016/S0301-9322(99)00024-5
Numerical data from Salehi et al. (2018), BOEM M16PS00059, Table 4.4,
experimental column, p. 43. See docs/validation-data.md for assumptions.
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
    sys.path.insert(0, str(ROOT / "python"))

from rumbal import run

# Air velocity at the top (m/s), water velocity (m/s), measured loss (kPa/m).
OBSERVATIONS = (
    (0.03, 0.18, 9.05),
    (0.03, 1.06, 9.70),
    (0.26, 0.18, 7.00),
    (0.26, 1.06, 8.50),
)
# Second option is the pre-existing drift_lift example, held fixed.
CLOSURES = {"homogeneous": None, "drift": dict(distribution=1.1, velocity_m_s=0.18)}
D = 0.200
P_TOP = 101325.0
RHO = dict(oil=820.0, water=995.7, gas=1.165)


def lift(jg, jw, drift, *, full_column=False):
    """Define reference conditions at the top, so reference Q = j A there."""
    area = math.pi * D**2 / 4
    length = 12.3 if full_column else 2.0
    pipe = dict(length_m=length, rise_m=length, diameter_m=D, roughness_m=0,
                segments=128 if full_column else 1, static_density_kg_m3=RHO["water"])
    if drift is not None:
        pipe["drift"] = drift
    bounds = (90_000.0, 300_000.0)
    # Oil is absent. A valid dead-oil table completes the common black-oil schema.
    oil = [dict(pressure_pa=p, b=1, viscosity_pa_s=0.001) for p in bounds]
    gas = [dict(pressure_pa=p, b=P_TOP/p if full_column else 1, viscosity_pa_s=1.86e-5)
           for p in bounds]
    water = dict(reference_pressure_pa=P_TOP, b=1, viscosity_pa_s=0.000798,
                 compressibility_pa_inv=0, viscosibility_pa_inv=0)
    pvt = dict(oil=dict(model="dead", points=oil), gas=dict(model="dry", points=gas),
               water=water)
    fluid = dict(pvt=pvt, density_kg_m3=RHO, min_pressure_pa=bounds[0], max_pressure_pa=bounds[1])
    return dict(schema_version=1, kind="multiphase_lift", pipe=pipe, fluid=fluid,
                outlet_pressure_pa=P_TOP, rate_sm3_s=dict(oil=0, gas=jg*area, water=jw*area))


def gradient(binary, case):
    result = run(case, binary=binary)
    dp = result["inlet_pressure_pa"] - case["outlet_pressure_pa"]
    if not (math.isfinite(dp) and dp > 0 and abs(result["residual_pa"]) < 1e-4):
        raise ValueError("nonphysical or unconverged pressure traverse")
    return dp / case["pipe"]["length_m"] / 1000


def calculate(binary):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["case", "closure", "air_m_s", "water_m_s", "measured_kpa_m",
                     "predicted_kpa_m", "error_kpa_m", "error_percent", "ideal_full_kpa_m"])
    for name, drift in CLOSURES.items():
        errors = []
        for i, (jg, jw, observed) in enumerate(OBSERVATIONS, 1):
            prediction = gradient(binary, lift(jg, jw, drift))
            sensitivity = gradient(binary, lift(jg, jw, drift, full_column=True))
            delta = prediction - observed
            errors.append(delta)
            writer.writerow([i, name, jg, jw, observed, f"{prediction:.6f}", f"{delta:.6f}",
                             f"{100*delta/observed:.4f}", f"{sensitivity:.6f}"])
        print(f"{name} bias {sum(errors)/len(errors):+.4f} kPa/m, "
              f"MAE {sum(map(abs, errors))/len(errors):.4f} kPa/m")
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rumbal", default=os.environ.get("RUMBAL_BIN", ROOT / "target/release/rumbal"))
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--check", action="store_true", help="compare with the recorded numerical results")
    action.add_argument("--output", type=Path, default=ROOT / "target/vertical.csv")
    args = parser.parse_args()
    data = calculate(args.rumbal)
    if args.check:
        if data != (HERE / "vertical.csv").read_text():
            raise SystemExit("vertical lift results changed, review assumptions and measured residuals")
    else:
        args.output.parent.mkdir(exist_ok=True, parents=True)
        args.output.write_text(data)


if __name__ == "__main__":
    main()
