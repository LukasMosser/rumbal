"""Generate paired Rumbal JSON and Darcy FIELD decks from synthetic input data.

Run with --check to verify the generated files without overwriting them.
Fixtures are defined in FIELD units. Both inputs are derived from these
definitions without querying either simulator.
"""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent / "cases"
DAY = 86400.0
PSI = 0.45359237 * 9.80665 / 0.0254**2
STB = 42 * 231 * 0.0254**3
MSCF = 1000 * 0.3048**3
CP = 1e-3
DX, DY, DZ, PHI = 1000, 500, 50, 0.2
CENTER = 5000
ROCK = (3000, 5e-6)
DENSITY = (50, 64, 0.055)
PVTW = (3000, 1.035, 3e-6, 0.6, 1.5e-6)
# PVDO and PVDG use (psia, B, cP). PVTO prepends Rs (Mscf/STB) to two such
# triples. PVTG uses psia followed by two (Rv in STB/Mscf, Bg, cP) triples.
# Gas B is in reservoir bbl/Mscf. The other factors use reservoir bbl/STB.
PVDO = [(100, 1.15, 2.2), (2500, 1.12, 2.6), (4700, 1.085, 2.8)]
PVTO = [
    (0.00, 100, 1.030, 1.75, 5100, 0.970, 2.00),
    (0.40, 1400, 1.126, 1.49, 6400, 1.062, 1.72),
    (0.80, 2600, 1.222, 1.23, 7600, 1.152, 1.41),
    (1.20, 3800, 1.318, 0.97, 8800, 1.232, 1.12),
    (1.50, 4700, 1.390, 0.80, 9700, 1.301, 0.93),
]
PVDG = [(100, 30, 0.012), (1400, 2.08, 0.016), (2600, 1.13, 0.021),
        (3800, 0.82, 0.026), (4700, 0.71, 0.030)]
PVTG = [
    (100, 0.003, 31, 0.013, 0, 30, 0.012),
    (1400, 0.010, 2.15, 0.017, 0, 2.08, 0.016),
    (2600, 0.023, 1.20, 0.022, 0, 1.13, 0.021),
    (3800, 0.045, 0.90, 0.028, 0, 0.82, 0.026),
    (4700, 0.060, 0.79, 0.032, 0, 0.71, 0.030),
]
SWOF = [(0.18, 0, 1), (0.38, 0.10, 0.55), (0.68, 0.45, 0.05), (1.0, 1, 0)]
SGOF = [(0, 0, 1), (0.04, 0.005, 0.78), (0.20, 0.12, 0.45), (0.82, 1, 0)]


@dataclass(frozen=True)
class Period:
    """BHP in psia, oil and water in STB/day and gas in Mscf/day."""

    days: int
    mode: str = ""
    target: float = 0
    water: float = 0
    gas: float = 0
    min_bhp: float = 150


@dataclass(frozen=True)
class Case:
    fluid: str
    pressure: float  # cell center psia, or contact datum pressure for wet gas
    sw: float
    sg: float
    rs: float | None  # saturation value if None
    periods: tuple[Period, ...]
    wi: float = 4.0  # completion factor in reservoir bbl cP / (day psi)


CASES = {
    "closed": Case("live", 2950, 0.34, 0.13, None, (Period(4),)),
    "dead_oil": Case("dead", 3200, 0.18, 0, 0, (Period(6, "ORAT", 500),)),
    "rate_limit": Case("dead", 3200, 0.18, 0, 0, (Period(8, "ORAT", 500, min_bhp=2725),)),
    "dry_gas": Case("dead", 3300, 0.25, 0.75, 0, (Period(6, "GRAT", 5500),)),
    "undersaturated": Case("live", 3600, 0.24, 0, 0.65, (Period(6, "ORAT", 450),)),
    "bubblepoint": Case("live", 3075, 0.18, 0, 0.90, (Period(9, "ORAT", 500),)),
    "redissolution": Case("live", 2990, 0.18, 0, 0.90,
                          (Period(5, "ORAT", 500), Period(5, "ORAT", 150, water=1250))),
    "three_phase": Case("live", 2650, 0.34, 0.13, None,
                        (Period(4, "ORAT", 220, water=400), Period(4, "GRAT", 750, gas=500))),
    "bhp": Case("live", 3550, 0.31, 0.07, None,
                (Period(4, "BHP", 3250), Period(4, "BHP", 3100, water=600))),
    "water_injection": Case("dead", 2700, 0.23, 0, 0, (Period(6, water=700),)),
    "gas_injection": Case("live", 2950, 0.18, 0, 0.90, (Period(6, gas=1100),)),
    "wet_gas": Case("wet", 3650, 0.18, 1 - 0.18, None, (Period(8, "GRAT", 6000),)),
    "wet_revap": Case("wet", 3650, 0.18, 1 - 0.18, None,
                      (Period(3, "GRAT", 6000), Period(5, "GRAT", 1000, gas=9000))),
}


def lerp(table, x):
    for (x0, y0), (x1, y1) in zip(table, table[1:]):
        if x0 <= x <= x1:
            return y0 + (x - x0) / (x1 - x0) * (y1 - y0)
    raise ValueError(f"{x} outside table")


def initial_field(case):
    """Return the pressure, Rs and Rv at the center, all in FIELD units."""
    p = case.pressure
    rv = 0.0
    if case.fluid == "wet":
        if case.sw != SWOF[0][0] or case.sg != 1 - case.sw or case.rs is not None:
            raise ValueError("EQUIL requires saturated gas and connate water")
        # EQUIL in a gas column. The solution uses one explicit midpoint step
        # from the datum at the cell bottom up 25 ft to the gridblock center.
        vapor = [(row[0], row[1]) for row in PVTG]
        inverse_b = [(row[0], 1 / row[2]) for row in PVTG]

        def gradient(pressure):
            rho_g = DENSITY[2] * MSCF / STB
            rho = (rho_g + lerp(vapor, pressure) * DENSITY[0]) * lerp(inverse_b, pressure)
            return rho / 144

        distance = -DZ / 2
        p += distance * gradient(p + 0.5 * distance * gradient(p))
        rv = lerp(vapor, p)
    rs = case.rs if case.rs is not None else lerp([(r[1], r[0]) for r in PVTO], p)
    return p, rs, rv


def point(p, b, mu):
    return dict(pressure_pa=p * PSI, b=b, viscosity_pa_s=mu * CP)


def pvt(case):
    if case.fluid == "dead":
        oil = dict(model="dead", points=[point(*row) for row in PVDO])
    else:
        oil = dict(model="live", branches=[
            dict(rs=row[0] * MSCF / STB, points=[point(*row[1:4]), point(*row[4:])])
            for row in PVTO
        ])
    if case.fluid == "wet":
        gas = dict(model="wet", branches=[
            dict(pressure_pa=row[0] * PSI, points=[
                dict(rv=rv * STB / MSCF, b=b * STB / MSCF, viscosity_pa_s=mu * CP)
                for rv, b, mu in (row[1:4], row[4:])
            ]) for row in PVTG
        ])
    else:
        gas = dict(model="dry", points=[point(p, b * STB / MSCF, mu) for p, b, mu in PVDG])
    water = dict(reference_pressure_pa=PVTW[0] * PSI, b=PVTW[1],
                 compressibility_pa_inv=PVTW[2] / PSI, viscosity_pa_s=PVTW[3] * CP,
                 viscosibility_pa_inv=PVTW[4] / PSI)
    return dict(oil=oil, gas=gas, water=water)


def model(case):
    schedule = []
    for period in case.periods:
        entry = dict(duration_s=DAY * period.days, steps=period.days, injection_sm3_s=dict(
            oil=0, water=period.water * STB / DAY, gas=period.gas * MSCF / DAY))
        if period.mode:
            if period.mode == "BHP":
                control = dict(type="bhp", pressure_pa=period.target * PSI)
            else:
                kind, unit = {"ORAT": ("oil_rate", STB), "GRAT": ("gas_rate", MSCF)}[period.mode]
                control = dict(type=kind, rate_sm3_s=period.target * unit / DAY,
                               min_bhp_pa=period.min_bhp * PSI)
            entry["producer"] = dict(connection_m3=case.wi * STB * CP / (DAY * PSI), control=control)
        schedule.append(entry)

    def curve(table):
        return [dict(s=s, kr=kr, kro=kro) for s, kr, kro in table]

    p, rs, rv = initial_field(case)
    return dict(
        kind="black_oil", schema_version=1, min_pressure_pa=200 * PSI, max_pressure_pa=4500 * PSI,
        rock=dict(reference_pressure_pa=ROCK[0] * PSI, pore_volume_m3=DX * DY * DZ * PHI * 0.3048**3,
                  compressibility_pa_inv=ROCK[1] / PSI),
        pvt=pvt(case), relperm=dict(water_oil=curve(SWOF), gas_oil=curve(SGOF)),
        initial=dict(pressure_pa=p * PSI, sw=case.sw, sg=case.sg,
                     rs=rs * MSCF / STB, rv=rv * STB / MSCF),
        schedule=schedule,
    )


def numbers(row):
    return " ".join(str(v) for v in row)


def deck(case):
    lines = ["-- Synthetic single cell. Generated by bench/tank/cases.py.",
             "RUNSPEC", "DIMENS 1 1 1 /", "FIELD", "OIL", "WATER", "GAS"]
    if case.fluid != "dead":
        lines.append("DISGAS")
    if case.fluid == "wet":
        lines.append("VAPOIL")
    lines.extend(["GRID", f"DX {DX} /", f"DY {DY} /", f"DZ {DZ} /",
                  f"TOPS {CENTER - DZ / 2} /", f"PORO {PHI} /",
                  "PERMX 100 /", "PERMY 100 /", "PERMZ 100 /", "PROPS",
                  f"ROCK {numbers(ROCK)} /", f"DENSITY {numbers(DENSITY)} /", f"PVTW {numbers(PVTW)} /"])

    def table(name, data, branch=False):
        lines.append(name)
        lines.extend("  " + numbers(row) + (" /" if branch else "") for row in data)
        lines.append("/")

    if case.fluid == "dead":
        table("PVDO", PVDO)
    else:
        table("PVTO", PVTO, True)
    if case.fluid == "wet":
        table("PVTG", PVTG, True)
    else:
        table("PVDG", PVDG)
    table("SWOF", [(*row, 0) for row in SWOF])
    table("SGOF", [(*row, 0) for row in SGOF])

    lines.append("SOLUTION")
    if case.fluid == "wet":
        datum = CENTER + DZ / 2
        lines.append(f"EQUIL {datum} {case.pressure} {datum} 0 {datum} 0 0 0 0 /")
    else:
        lines.extend([f"PRESSURE {case.pressure} /", f"SWAT {case.sw} /", f"SGAS {case.sg} /"])
        if case.fluid == "live":
            lines.append(f"RS {initial_field(case)[1]} /")
    lines.extend(["SUMMARY", "BPR", "  1 1 1 /", "/", "SCHEDULE"])
    wells = {}
    if any(bool(p.mode) != bool(case.periods[0].mode) for p in case.periods):
        raise ValueError("Darcy fixtures cannot add or remove a producer between periods")
    if case.periods[0].mode:
        wells["P1"] = "GAS" if case.periods[0].mode == "GRAT" else "OIL"
    if any(p.water for p in case.periods):
        wells["IW"] = "WATER"
    if any(p.gas for p in case.periods):
        wells["IG"] = "GAS"
    if wells:
        table("WELSPECS", [(name, "FIELD", 1, 1, CENTER, fluid) for name, fluid in wells.items()], True)
        table("COMPDAT", [(name, 1, 1, 1, 1, "OPEN", "*", case.wi, 0.5) for name in wells], True)
    for p in case.periods:
        if p.mode:
            row = {
                "BHP": f"5* {p.target}",
                "ORAT": f"{p.target} 4* {p.min_bhp}",
                "GRAT": f"2* {p.target} 2* {p.min_bhp}",
            }[p.mode]
            lines.extend(["WCONPROD", f"  P1 OPEN {p.mode} {row} /", "/"])
        if "IW" in wells or "IG" in wells:
            lines.append("WCONINJE")
            for name, rate in [("IW", p.water), ("IG", p.gas)]:
                if name in wells:
                    lines.append(f"  {name} {wells[name]} OPEN RATE {rate} * 100000 /")
            lines.append("/")
        lines.extend(["TSTEP 1 /"] * p.days)
    return "\n".join([*lines, "END", ""])


def build() -> dict[str, tuple[dict, str]]:
    """Return a fresh SI case and equivalent FIELD deck for each fixture."""
    return {name: (model(case), deck(case)) for name, case in CASES.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if the saved inputs are stale")
    args = parser.parse_args()
    if args.check:
        extras = [p for p in HERE.glob("*") if p.suffix in {".DATA", ".json"} and p.stem not in CASES]
        if extras:
            raise SystemExit(f"unexpected fixtures: {sorted(str(path) for path in extras)}")
    else:
        HERE.mkdir(exist_ok=True)
    for name, (data, text) in build().items():
        for suffix, value in [("DATA", text), ("json", json.dumps(data, indent=2, allow_nan=False) + "\n")]:
            path = HERE / f"{name}.{suffix}"
            if args.check:
                if not path.is_file() or path.read_text() != value:
                    raise SystemExit(f"stale fixture: {path}")
            else:
                path.write_text(value)


if __name__ == "__main__":
    main()
