"""Paired connected-tank inputs derived from common, synthetic FIELD data.

Run with --check to audit the checked-in cases or without it to regenerate.
There is no simulator dependency. Every physical cell maps to one Rumbal tank
in Darcy block order. A numerical aquifer consists of one or more water cells.
"""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent / "cases"
if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parents[2]))

from bench.tank import cases as single
from bench.tank.cases import CP, DAY, DX, DY, DZ, PSI, STB, Period, numbers

FT = 0.3048
LB = 0.45359237
# Darcy's FIELD conversion in src/fluid.rs, then bbl cP/(day psi) to m³.
MD_FT_TO_M3 = 0.001127116 * STB * CP / (DAY * PSI)


@dataclass(frozen=True)
class Cell:
    p: float  # psia at center, or at the common contact for wet gas EQUIL
    sw: float = 0.18
    sg: float = 0
    rs: float | None = 0  # Mscf/STB, None requests saturation
    phi: float = 0.20
    k: float = 100  # mD, isotropic
    aquifer: bool = False


@dataclass(frozen=True)
class Grid:
    fluid: str
    cells: tuple[Cell, ...]
    periods: tuple[Period, ...]
    ny: int = 1
    nz: int = 1

    @property
    def dims(self):
        return len(self.cells) // (self.ny * self.nz), self.ny, self.nz

    def ijk(self, i):
        nx, ny, _ = self.dims
        return 1 + i % nx, 1 + i // nx % ny, 1 + i // (nx * ny)

    def center(self, i):
        return single.CENTER + (self.ijk(i)[2] - 1) * DZ

    def local(self, i):
        c = self.cells[i]
        return single.Case(self.fluid, c.p, c.sw, c.sg, c.rs, self.periods)


WET = Cell(3650, 0.18, 1 - 0.18, None)
CASES = {
    "equilibration": Grid("dead", (
        Cell(3300, k=200), Cell(2900, k=200),
    ), (Period(8),)),
    "bubblepoint": Grid("live", (
        Cell(2970, rs=0.90), Cell(2970, rs=0.90),
    ), (Period(10, "ORAT", 450),)),
    "flow_reversal": Grid("dead", (
        Cell(3150, 0.38), Cell(3000, 0.34),
    ), (Period(3), Period(6, water=1200))),
    "countercurrent": Grid("live", (
        Cell(3000, 0.38, 0.12, None, k=0.1), Cell(3010, 0.35, 0.15, None, k=0.1),
    ), (Period(6),), nz=2),
    "finite_aquifer": Grid("dead", (
        Cell(3100, 0.25), Cell(3100, 1, phi=0.35, aquifer=True),
    ), (Period(5, "ORAT", 450), Period(5, "ORAT", 120))),
    "aquifer_chain": Grid("dead", (
        Cell(3100, 0.24), Cell(3100, 1, k=220, aquifer=True),
        Cell(3100, 1, phi=0.25, k=80, aquifer=True), Cell(3100, 1, phi=0.32, k=140, aquifer=True),
    ), (Period(5, "BHP", 2775), Period(5, "BHP", 2925))),
    "aquifer_support": Grid("dead", (
        Cell(3190, 0.33, 0.12), Cell(3200, 0.37, 0.05), Cell(3250, 1, phi=0.30, aquifer=True),
    ), (Period(7, "ORAT", 290),)),
    "three_phase": Grid("live", (
        Cell(2690, 0.32, 0.11, None), Cell(2730, 0.27, 0.08, None, k=65),
        Cell(2780, 0.34, 0.13, None),
    ), (Period(4, "ORAT", 220, gas=300), Period(4, "GRAT", 750, gas=500))),
    "rate_limit": Grid("dead", (
        Cell(3200, phi=0.15, k=125), Cell(3200, phi=0.12, k=10),
        Cell(3200, phi=0.30, k=200), Cell(3200, k=90), Cell(3200, phi=0.25, k=400),
    ), (Period(9, "ORAT", 500, min_bhp=2725),)),
    "waterflood": Grid("live", (
        Cell(3250, 0.26, rs=0.70), Cell(3250, 0.34, rs=0.80, k=80),
        Cell(3250, 0.35, rs=0.75, k=400), Cell(3250, 0.45, rs=0.66),
    ), (Period(5, "ORAT", 275, water=550), Period(5, "BHP", 2925, water=600)), ny=2),
    "wet_gas": Grid("wet", (WET, WET), (Period(6, "GRAT", 6000),)),
}


def tank_id(i):
    return f"T{i + 1}"


def connections(grid):
    """Series resistance across each pair of equal-size half cells."""
    nx, ny, _ = grid.dims
    for i, cell in enumerate(grid.cells):
        for pos, count, length, stride in zip(grid.ijk(i), grid.dims, (DX, DY, DZ), (1, nx, nx * ny)):
            if pos == count:
                continue
            j = i + stride
            area = DX * DY * DZ / length
            resistance = 0.5 * length * (1 / cell.k + 1 / grid.cells[j].k) / area
            yield {"from": tank_id(i), "to": tank_id(j), "transmissibility_m3": MD_FT_TO_M3 / resistance}


def model(grid):
    # Use the same SI conventions and data as the single-cell fixtures.
    base = single.model(grid.local(0))
    tanks = []
    for i, cell in enumerate(grid.cells):
        local = single.model(grid.local(i))
        rock = dict(local["rock"], pore_volume_m3=DX * DY * DZ * cell.phi * FT**3)
        tanks.append(dict(id=tank_id(i), rock=rock, depth_m=grid.center(i) * FT,
                          initial=local["initial"], aquifer=cell.aquifer))
    schedule = []
    for step in base["schedule"]:
        controls = []
        if "producer" in step:
            controls.append(dict(tank=tank_id(0), producer=step["producer"]))
        if any(step["injection_sm3_s"].values()):
            controls.append(dict(tank=tank_id(len(tanks) - 1), injection_sm3_s=step["injection_sm3_s"]))
        schedule.append(dict(duration_s=step["duration_s"], steps=step["steps"], controls=controls))
    densities = {c: rho * LB / FT**3 for c, rho in zip(("oil", "water", "gas"), single.DENSITY)}
    return dict(kind="connected_black_oil", schema_version=1,
                min_pressure_pa=base["min_pressure_pa"], max_pressure_pa=base["max_pressure_pa"],
                pvt=base["pvt"], relperm=base["relperm"], density_kg_m3=densities,
                tanks=tanks, connections=list(connections(grid)), schedule=schedule)


def deck(grid):
    n = len(grid.cells)
    if n != grid.dims[0] * grid.ny * grid.nz or min(grid.dims) <= 0:
        raise ValueError("grid size and cell count disagree")
    exemplar = grid.local(0)
    lines = ["-- Generated by bench/connected/cases.py.", "RUNSPEC", f"DIMENS {numbers(grid.dims)} /",
             "FIELD", "OIL", "WATER", "GAS"]
    if grid.fluid != "dead":
        lines.append("DISGAS")
    if grid.fluid == "wet":
        lines.append("VAPOIL")
    lines.extend(["GRID", f"DX {n}*{DX} /", f"DY {n}*{DY} /", f"DZ {n}*{DZ} /"])

    def array(key, values):
        lines.append(f"{key} {numbers(values)} /")

    def table(key, rows):
        lines.append(key)
        lines.extend("  " + numbers(row) + " /" for row in rows)
        lines.append("/")

    array("TOPS", (grid.center(i) - DZ / 2 for i in range(n)))
    array("PORO", (c.phi for c in grid.cells))
    for key in ("PERMX", "PERMY", "PERMZ"):
        array(key, (c.k for c in grid.cells))

    # Copy the common PROPS section and unchanged control records from the
    # single-cell generator. Geometry, initial arrays and completions differ.
    template = single.deck(exemplar).splitlines()
    lines.extend(template[template.index("PROPS"):template.index("SOLUTION") + 1])
    if grid.fluid == "wet":
        if grid.nz != 1 or any(c.p != exemplar.pressure for c in grid.cells):
            raise ValueError("wet-gas initialization requires a common contact and equal depths")
        lines.append(template[template.index("SOLUTION") + 1])
    else:
        array("PRESSURE", (c.p for c in grid.cells))
        array("SWAT", (c.sw for c in grid.cells))
        array("SGAS", (c.sg for c in grid.cells))
        if grid.fluid == "live":
            array("RS", (single.initial_field(grid.local(i))[1] for i in range(n)))
    lines.append("SUMMARY")
    table("BPR", (grid.ijk(i) for i in range(n)))
    lines.append("SCHEDULE")

    # One single-completion producer at block 1 and/or injector at block n.
    wells = {}
    if grid.periods[0].mode:
        wells["P1"] = (0, "GAS" if grid.periods[0].mode == "GRAT" else "OIL")
    if any(p.water for p in grid.periods):
        wells["IW"] = (n - 1, "WATER")
    if any(p.gas for p in grid.periods):
        wells["IG"] = (n - 1, "GAS")
    if "IW" in wells and "IG" in wells:
        raise ValueError("only one injector per fixture")
    if wells:
        table("WELSPECS", ((w, "FIELD", *grid.ijk(i)[:2], grid.center(i), phase)
                            for w, (i, phase) in wells.items()))
        table("COMPDAT", ((w, *grid.ijk(i), grid.ijk(i)[2], "OPEN", "*", exemplar.wi, 0.5)
                          for w, (i, _) in wells.items()))
    first = next(i for i, row in enumerate(template) if row.startswith(("WCON", "TSTEP")))
    return "\n".join(lines + template[first:]) + "\n"


def build():
    return {name: (model(grid), deck(grid)) for name, grid in CASES.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail on stale or unpaired inputs")
    args = parser.parse_args()
    if args.check:
        extras = [p for p in HERE.glob("*") if p.suffix in {".DATA", ".json"} and p.stem not in CASES]
        if extras:
            raise SystemExit(f"unexpected fixtures: {extras}")
    else:
        HERE.mkdir(exist_ok=True)
    for name, (data, text) in build().items():
        for suffix, content in (("DATA", text), ("json", json.dumps(data, indent=2, allow_nan=False) + "\n")):
            path = HERE / f"{name}.{suffix}"
            if args.check:
                if not path.is_file() or path.read_text() != content:
                    raise SystemExit(f"stale fixture: {path}")
            else:
                path.write_text(content)


if __name__ == "__main__":
    main()
