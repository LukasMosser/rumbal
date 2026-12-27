"""Extract region 1 fluid properties and simulated field totals from VOLVE_2016.PRT.

Data from Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas
Norge AS and NPD. See https://www.equinor.com/energy/volve-data-sharing.
"""

from datetime import date
from io import BufferedReader, BytesIO
from itertools import islice
from pathlib import Path
from zipfile import ZipFile

if __package__:
    from .workbook import verified_bytes
else:
    from workbook import verified_bytes


URL = (
    "https://raw.githubusercontent.com/f0nzie/volve_eclipse_reservoir/"
    "0d34eaf1be7003a6c251dea938de3e3738501d71/inst/rawdata/VOLVE_2016.zip"
)
SHA256 = "ebe070685b6f53b0f71760538609ec8e5f3855c237de3b3bf5dfe6c59b050327"
OIL, WATER, GAS = 21_967_455, 81_270_001, 3_036_404_371  # initial Sm³
P0 = 329.61  # bar absolute
BAR = 100_000
MONTHS = b"JAN FEB MAR APR MAY JUN JLY AUG SEP OCT NOV DEC".split()


def _point(p, b, mu):
    return dict(pressure_pa=p * BAR, b=b, viscosity_pa_s=mu * 1e-3)


def _extend(branch, neighbor, pressure):
    """Synthetic live-oil endpoints at 1 and 500 bar for Rumbal's table domain."""
    first, other = branch["points"][0], neighbor["points"][0]
    shift = pressure * BAR - first["pressure_pa"]
    t = shift / (other["pressure_pa"] - first["pressure_pa"])
    # Continue saturated Rs and Bo by secants. Extrapolate the upper viscosity
    # in log space to keep it positive. Anchor the low branch at zero Rs.
    rs = branch["rs"] + t * (neighbor["rs"] - branch["rs"]) if pressure > 1 else 0.0
    b_scale = 1 + t * (other["b"] / first["b"] - 1)
    ratio = other["viscosity_pa_s"] / first["viscosity_pa_s"]
    mu_scale = ratio**t if pressure > 1 else 1 + t * (ratio - 1)
    # Keep the nearest branch's fractional changes at equal overpressure.
    return dict(rs=rs, points=[
        dict(pressure_pa=p["pressure_pa"] + shift, b=p["b"] * b_scale,
             viscosity_pa_s=p["viscosity_pa_s"] * mu_scale)
        for p in branch["points"]
    ])


def _pvt(lines):
    # First region in the echoed deck. Every data line begins with " 1:".
    def table(keyword):
        for line in lines:
            if line.rstrip() == b" 1: " + keyword:
                break
        else:
            raise ValueError(f"Missing {keyword!r} table")
        for line in lines:
            data = line[3:].partition(b"--")[0].strip()
            if data == b"/":
                return
            if data:
                yield list(map(float, data.rstrip(b"/").split()))
                if data.endswith(b"/") and keyword != b"PVTO":
                    return

    p, b, cw, mu, cv = next(table(b"PVTW"))
    water = dict(reference_pressure_pa=p * BAR, b=b, viscosity_pa_s=mu * 1e-3,
                 compressibility_pa_inv=cw / BAR, viscosibility_pa_inv=cv / BAR)
    branches = []
    for row in table(b"PVTO"):
        if len(row) == 4:
            branches.append(dict(rs=row.pop(0), points=[]))
        branches[-1]["points"].append(_point(*row))
    branches = [_extend(branches[0], branches[1], 1), *branches,
                _extend(branches[-1], branches[-2], 500)]
    gas = [_point(*row) for row in table(b"PVDG")]
    # Hold p Bg and gas viscosity fixed above the tabulated 350 bar.
    last = gas[-1]
    gas.append(dict(pressure_pa=500 * BAR, b=last["b"] * last["pressure_pa"] / (500 * BAR),
                    viscosity_pa_s=last["viscosity_pa_s"]))
    return dict(oil=dict(model="live", branches=branches),
                gas=dict(model="dry", points=gas), water=water)


def _totals(line, label):
    # Colon-separated component columns. Their last entries include all phases.
    if not line.strip().startswith(b":" + label):
        raise ValueError(f"Missing {label!r} in FIELD TOTALS")
    return tuple(float(column.split()[-1]) for column in line.split(b":")[2:5])


def _history(lines):
    history = []
    for line in lines:
        if not line.startswith(b"  BALANCE  AT"):
            continue
        block = list(islice(lines, 20))
        if len(block) != 20 or b"FIELD TOTALS" not in block[5] or b"BARSA" not in block[6]:
            raise ValueError("Missing FIELD TOTALS or absolute pressure")
        _, number, day, month, year = block[0].split()[:5]
        stamp = date(int(year), MONTHS.index(month) + 1, int(day))
        if (int(number) != len(history) or
                (stamp - date(2007, 12, 31)).days != float(line.split()[2]) or
                (history and stamp.isoformat() <= history[-1]["date"])):
            raise ValueError("Inconsistent simulation report sequence or date")
        pressure = float(block[6].split(b"=")[1].split()[0])
        oil, water, gas = _totals(block[15], b"OUTFLOW THROUGH WELLS")
        if not history and (pressure != P0 or any((oil, water, gas)) or
                            _totals(block[13], b"CURRENTLY IN PLACE") != (OIL, WATER, GAS)):
            raise ValueError("Unexpected initial FIELD TOTALS")
        history.append(dict(date=stamp.isoformat(), pressure_bar=pressure,
                            oil=oil, water=water, gas=gas))
    return history


def load(path: Path, *, download=False) -> tuple[dict, list[dict]]:
    """Return SI fluid tables and simulated PAV (bara) with net well outflows (Sm³)."""
    data = verified_bytes(path, URL, SHA256, 25_000_000, download=download)
    with ZipFile(BytesIO(data)) as archive, BufferedReader(archive.open("VOLVE_2016.PRT")) as lines:
        pvt = _pvt(lines)
        history = _history(lines)
    if len(history) != 340 or history[-1]["date"] != "2016-10-01":
        raise ValueError("Expected all 340 reports from the pinned simulation")
    return pvt, history
