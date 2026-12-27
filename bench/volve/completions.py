"""Extract the logical grid and resolved well connections from the pinned Volve print file.

The model's depth datum and the connection diameter are simulator quantities.
See completions.md for provenance, mapping assumptions and limits.
"""

from collections import Counter
from datetime import date, timedelta
from io import BufferedReader, BytesIO
from itertools import islice
from pathlib import Path
from zipfile import ZipFile

from . import reference
from .workbook import verified_bytes

NX, NY, NZ = 108, 100, 63
START = date(2007, 12, 31)
# Wellbore names in the daily workbook. Keep simulation-only wells unmapped.
WORKBOOK = {
    "P-F-1C": "15/9-F-1 C", "P-F-11B": "15/9-F-11", "P-F-12": "15/9-F-12",
    "P-F-14": "15/9-F-14", "P-F-15D": "15/9-F-15 D", "P-F-5": "15/9-F-5",
    "I-F-4": "15/9-F-4", "I-F-5": "15/9-F-5",
}


def _index(i, j, k):
    """ECLIPSE logical I runs fastest. The deck starts at (1,1,1)."""
    if not (1 <= i <= NX and 1 <= j <= NY and 1 <= k <= NZ):
        raise ValueError(f"Invalid grid index {(i, j, k)}")
    return ((k-1)*NY + j-1)*NX + i-1


def _array(lines, keyword, convert=int):
    values = bytearray()
    for line in lines:
        if line.rstrip() == b" 1: " + keyword:
            break
    for line in lines:
        data, slash, _ = line[3:].partition(b"/")
        values.extend(map(convert, data.split()))
        if slash:
            break
    if len(values) != NX*NY*NZ:
        raise ValueError(f"Missing or incomplete {keyword!r} array")
    return values


def _columns(regions, nx, ny):
    """Modal FIPNUM over positive input cells. Break ties by first occurrence in K."""
    def column(index):
        counts = Counter(regions[index::nx*ny])
        counts.pop(0, None)
        return max(counts, key=counts.get, default=0)

    return [[column(nx*j+i) for i in range(nx)] for j in range(ny)]


def _regions(lines):
    regions = _array(lines, b"FIPNUM")
    equilibrium = _array(lines, b"EQLNUM")
    patches = 0
    for line in lines:
        if line.startswith(b" 0: SCHEDULE"):
            break
        if line.startswith((b" 1:  FIPNUM ", b" 1:  EQLNUM ")):
            region, i, i2, j, j2, k, k2 = map(int, line.split()[2:9])
            if (i, j, k) != (i2, j2, k2):
                raise ValueError("Expected a single-cell FIPNUM correction")
            target = regions if b"FIPNUM" in line else equilibrium
            target[_index(i, j, k)] = region
            patches += 1
    if patches != 26 or regions != equilibrium:
        raise ValueError("Unexpected Volve FIPNUM edits")
    return regions


def _grid(lines):
    act = _array(lines, b"ACTNUM")
    poro = _array(lines, b"PORO", lambda x: float(x) > 0)
    barriers = []
    for line in lines:
        if line.startswith(b" ******** START OF INCLUDED FILE FIPNUM_2013"):
            break
        # Only explicit EQUALS edits, excluding comments and MULTZ.
        if not line.startswith((b" 0:   'PORO'", b" 0:   'MULTX'", b" 0:   'MULTY'")):
            continue
        keyword, value, *box = line[3:].split(b"/")[0].split()
        i1, i2, j1, j2, k1, k2 = map(int, box)
        if keyword == b"'PORO'":
            if float(value) != 0:
                raise ValueError("Unexpected porosity edit")
            for k in range(k1, k2+1):
                for j in range(j1, j2+1):
                    p = _index(i1, j, k)
                    poro[p:p+i2-i1+1] = bytes(i2-i1+1)
        else:
            barriers.append(dict(axis=keyword[-2:-1].decode(), factor=float(value),
                                 i1=i1, i2=i2, j1=j1, j2=j2, k1=k1, k2=k2))

    regions = _regions(lines)
    masked = bytearray(r if a and p else 0 for r, a, p in zip(regions, act, poro))
    if len(barriers) != 53 or len(masked)-masked.count(0) != 203_522:
        raise ValueError("Unexpected Volve region edits, restrictions or pre-MINPV cell count")
    return masked, barriers


def _declarations(lines):
    """Keep the echoed grid addresses for cross-checking the later resolved tables."""
    heads, cells = {}, set()
    for line in lines:
        if b"READING DIMENS" in line:
            break
        keyword = line[3:].strip()
        if keyword not in (b"WELSPECS", b"COMPDAT"):
            continue
        for line in lines:
            data = line[3:].split(b"--")[0].strip()
            if data == b"/":
                break
            if not data:
                continue
            fields = data.replace(b"'", b"").split()
            name = fields[0].decode()
            if keyword == b"WELSPECS":
                heads[name] = tuple(map(int, fields[2:4]))
            else:
                i, j, k1, k2 = map(int, fields[1:5])
                cells.update((name, i, j, k) for k in range(k1, k2+1))
    return heads, cells


def _tables(lines, regions, heads, cells):
    wells, rows = {}, []
    for line in lines:
        if line.startswith(b"  WELSPECS AT"):
            stamp = (START + timedelta(days=float(line.split()[2]))).isoformat()
        if line.endswith(b"WELL SPECIFICATION DATA\n"):
            for _ in islice(lines, 7):
                pass
            for line in lines:
                if b"----" in line:
                    break
                _, name, group, address, datum, *_ = (t.strip() for t in line.decode().split(":"))
                i, j = map(int, address.split(","))
                if heads.get(name) != (i, j):
                    raise ValueError(f"Unmatched WELSPECS head for {name}")
                wells[name] = dict(i=i, j=j, datum_m=float(datum), group=group,
                                   workbook=WORKBOOK.get(name))
        if not line.endswith(b"WELL CONNECTION DATA\n"):
            continue
        for _ in islice(lines, 7):
            pass
        for line in lines:
            if line.startswith(b"  # COMPLETION NUMBERS"):
                break
            if b"----" in line:
                continue
            _, name, address, number, depth, status, _, cf, diam, kh, *_ = (
                t.strip() for t in line.decode().split(":"))
            i, j, k = map(int, address.split(","))
            region = regions[_index(i, j, k)]
            if not region or (name, i, j, k) not in cells or status not in ("OPEN", "SHUT"):
                raise ValueError(f"Unresolved COMPDAT connection for {name} at {address}")
            rows.append(dict(date=stamp, well=name, number=int(number), i=i, j=j, k=k,
                             region=region, status=status, depth_m=float(depth),
                             diameter_m=float(diam), kh_md_m=float(kh), cf_cp_m3_day_bar=float(cf)))
    return wells, rows


def _summarize(series):
    """Count unique cells across snapshots, never K spans or repeated declarations."""
    last = series[-1]["date"]
    path = list(dict.fromkeys((c["i"], c["j"]) for c in series if c["date"] == last))
    opened = {(r["i"], r["j"], r["k"]): r for r in series if r["status"] == "OPEN"}
    depths = [r["depth_m"] for r in opened.values()]
    layers = [k for i, j, k in opened]
    return dict(path=[list(p) for p in path], regions=sorted({r["region"] for r in opened.values()}),
                open_ij=[list(p) for p in path if any(p == key[:2] for key in opened)],
                k_min=min(layers, default=None), k_max=max(layers, default=None),
                depth_min_m=min(depths, default=None), depth_max_m=max(depths, default=None),
                open_count=len(opened))


def load(path: Path, *, download=False):
    """Return a JSON-ready index map, well specifications and dated connection snapshots."""
    data = verified_bytes(path, reference.URL, reference.SHA256, 25_000_000, download=download)
    with ZipFile(BytesIO(data)) as archive, BufferedReader(archive.open("VOLVE_2016.PRT")) as lines:
        regions, barriers = _grid(lines)
        heads, cells = _declarations(lines)
        wells, rows = _tables(lines, regions, heads, cells)
    keys = {(r["date"], r["well"], r["i"], r["j"], r["k"]) for r in rows}
    if len(keys) != 2214 or len(keys) != len(rows) or len(wells) != 13 or wells.keys() != heads.keys():
        raise ValueError("Unexpected well or connection count in VOLVE_2016.PRT")
    for name, spec in wells.items():
        spec.update(_summarize([r for r in rows if r["well"] == name]))
    return dict(nx=NX, ny=NY, nz=NZ, map=_columns(regions, NX, NY),
                barriers=barriers, wells=wells, connections=rows)
