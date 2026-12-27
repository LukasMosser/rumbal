"""Read the pinned Volve workbook without executing formulas or hiding filtered rows.

Data from Equinor, ExxonMobil Exploration & Production Norway AS, Bayerngas
Norge AS and NPD. See https://www.equinor.com/energy/volve-data-sharing.
"""

from collections import defaultdict
from dataclasses import dataclass
import datetime as dt
from hashlib import sha256
from io import BytesIO
from math import fsum
from pathlib import Path
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile


URL = (
    "https://raw.githubusercontent.com/f0nzie/volve_eclipse_reservoir/"
    "0d34eaf1be7003a6c251dea938de3e3738501d71/inst/rawdata/Volve%20production%20data.xlsx"
)
SHA256 = "7e9f7056af9bb89e907ce1b05ec85090e611021e072b6ecd395b5641a0689da9"
MONTHLY = {"hours": "E", "oil": "F", "gas": "G", "water": "H", "injection": "J"}


@dataclass(frozen=True)
class Row:
    """Daily standard volumes in Sm³, reported onstream hours and pressures in bar."""

    date: dt.date
    well: str
    producer: bool
    hours: float | None
    oil: float | None
    water: float | None
    gas: float | None
    injection: float | None
    dhp: float | None
    whp: float | None


def _sheet(book, strings, number):
    # Both sheets use columns A–X at most. Retain cell coordinates for sparse rows.
    with book.open(f"xl/worksheets/sheet{number}.xml") as stream:
        for _, row in ET.iterparse(stream):
            if not row.tag.endswith("}row"):
                continue
            cells = {}
            for cell in row:
                value = cell.findtext("{*}v")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                elif value:
                    value = float(value)
                cells[cell.get("r")[0]] = None if value in ("", "NULL") else value
            yield cells
            row.clear()


def _reconcile(rows, monthly):
    groups = defaultdict(list)
    for r in rows:
        groups[r.well, r.date.year, r.date.month].append(r)
    if groups.keys() != monthly.keys():
        raise ValueError("Daily and monthly well-month keys differ")

    checks = {}
    for name, column in MONTHLY.items():
        errors = {}
        missing = []
        for (well, year, month), group in groups.items():
            label = f"{well} {year:04}-{month:02}"
            daily = [getattr(r, name) for r in group if getattr(r, name) is not None]
            reported = monthly[well, year, month][column]
            if not daily and reported is None:
                continue
            if not daily or reported is None:
                # In March 2008 F-4 has a reported zero WI and no daily WI values.
                missing.append({"well_month": label, "daily": fsum(daily) if daily else None,
                                "monthly": reported})
                continue
            errors[label] = fsum(daily) - reported
        worst = max(errors, key=lambda k: abs(errors[k]), default=None)
        checks[name] = {
            "compared": len(errors),
            "unpaired": missing,
            "worst_well_month": worst,
            "worst_daily_minus_monthly": errors.get(worst),
        }
    return checks


def _parse(book):
    strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    daily = _sheet(book, strings, 1)
    monthly = _sheet(book, strings, 2)
    next(daily)
    next(monthly)
    rows = []
    role_conflicts = 0
    for c in daily:
        # FLOW_KIND agrees with the volume columns even when WELL_TYPE differs.
        producer = {"production": True, "injection": False}[c["W"]]
        role_conflicts += producer != (c["X"] == "OP")
        rows.append(Row(dt.date(1899, 12, 30) + dt.timedelta(days=c["A"]),
                        c["D"], producer, c["I"], c["S"], c["U"], c["T"],
                        c["V"], c["J"], c["P"]))
    if len({(r.date, r.well, r.producer) for r in rows}) != len(rows):
        raise ValueError("Duplicate Volve date, well and flow kind")

    totals = {}
    for c in monthly:
        if not c.get("A"):  # Omit units, cached SUM and 'From simulator' footers.
            continue
        key = c["A"], int(c["C"]), int(c["D"])
        if key in totals:
            raise ValueError(f"Duplicate monthly record for {key}")
        totals[key] = c

    stats = {}
    for name in [*MONTHLY, "dhp", "whp"]:
        values = [getattr(r, name) for r in rows if getattr(r, name) is not None]
        stats[name] = {
            "missing": len(rows) - len(values),
            "zero": values.count(0),
            "negative": sum(v < 0 for v in values),
            "negative_sum": fsum(v for v in values if v < 0),
        }
    return rows, {
        "url": URL, "sha256": SHA256,
        "unique_well_date_role_rows": len(rows),
        "wells": sorted({r.well for r in rows}),
        "flow_kind_well_type_conflicts": role_conflicts,
        "over_24_hours": sum((r.hours or 0) > 24 for r in rows),
        "volume_without_positive_hours": sum(
            (r.hours or 0) <= 0 and any([r.oil, r.gas, r.water, r.injection]) for r in rows
        ),
        "columns": stats,
        "well_months": len(totals),
        "monthly_check": _reconcile(rows, totals),
    }


def verified_bytes(path: Path, url: str, digest: str, limit: int, *, download=False) -> bytes:
    """Fetch only on explicit request. Reject unexpected bytes before parsing or caching."""
    fetch = download and not path.exists()
    if fetch:
        with urlopen(url, timeout=90) as response:
            data = response.read(limit + 1)
    else:
        with path.open("rb") as stream:
            data = stream.read(limit + 1)
    if len(data) > limit or sha256(data).hexdigest() != digest:
        raise ValueError(f"Volve SHA-256 or size mismatch for {path.name}")
    if fetch:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(data)
    return data


def load(path: Path, *, download=False) -> tuple[list[Row], dict]:
    """Read the original production workbook and reconcile both sheets by well and month."""
    data = verified_bytes(path, URL, SHA256, 3_000_000, download=download)
    with ZipFile(BytesIO(data)) as book:
        return _parse(book)
