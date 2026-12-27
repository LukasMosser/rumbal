"""Align Volve Darcy history and OPM Flow exports by cell address and elapsed days."""
import argparse
from array import array
from collections import Counter, defaultdict
import csv
from datetime import date
import json
from math import isfinite, fsum
from pathlib import Path
import re
import struct
import sys
from xml.sax.saxutils import escape

from .__main__ import save_csv, save_json
from .atlas import read, table
from .upscale import INK, SEA, ORANGE, FAINT, label, line

FIELD = ("FPR", "FOPR", "FWPR", "FGPR", "FWIR", "FOPT", "FWPT", "FGPT", "FWIT",
         "FOIP", "FWIP", "FGIP")
WELL = ("WBHP", "WOPR", "WWPR", "WGPR", "WWIR")
CELLS = {"pressure": "PRESSURE", "sw": "SWAT", "sg": "SGAS", "rs": "RS"}
GRID = {"ACTNUM", "NNC1", "NNC2", "GRIDHEAD"}
INIT = {"PORV", "DEPTH", "TRANX", "TRANY", "TRANZ", "TRANNNC", "INTEHEAD"}
STATE = {"SEQNUM", "DOUBHEAD", "INTEHEAD", "ENDSOL", *CELLS.values(), "ZWEL", "IWEL", "ICON", "XCON"}


def record(stream):
    head = stream.read(4)
    if not head:
        return None
    if len(head) != 4:
        raise ValueError("Truncated Eclipse record length")
    size = int.from_bytes(head, "big")
    if size > 64 << 20:
        raise ValueError("Bad unformatted record size")
    body = stream.read(size)
    if len(body) != size or stream.read(4) != head:
        raise ValueError("Incomplete Eclipse record")
    return body


def arrays(path, select=None):
    """Read big-endian Fortran records. Each keyword can span multiple blocks."""
    with path.open("rb") as stream:
        while (header := record(stream)) is not None:
            if len(header) != 16:
                raise ValueError("Malformed keyword record")
            key, n, kind = struct.unpack(">8si4s", header)
            key, kind = key.decode("ascii").strip(), kind.decode("ascii")
            if n < 0:
                raise ValueError(f"Invalid {key} count")
            code = {"INTE": "i", "LOGI": "i", "REAL": "f", "DOUB": "d", "MESS": "b"}.get(kind)
            if code:
                width = struct.calcsize(">"+code)
            elif kind.startswith("C"):
                width = 8 if kind == "CHAR" else int(kind[1:])
            else:
                raise ValueError(f"Unsupported Eclipse type {kind}")
            needed = select is None or key in select
            remaining, body = n*width, bytearray()
            while remaining:
                chunk = record(stream)
                if not chunk or len(chunk) > remaining or len(chunk) % width:
                    raise ValueError(f"Invalid {key} block")
                remaining -= len(chunk)
                if needed:
                    body.extend(chunk)
            if not needed:
                continue
            if code:
                values = array(code)
                values.frombytes(body)
                if sys.byteorder == "little":
                    values.byteswap()
            else:
                values = [x.decode("ascii").strip() for x, in struct.iter_unpack(f">{width}s", body)]
            yield key, values


def vectors(path, selected):
    result = {}
    for key, values in arrays(path, selected):
        if key in result:
            raise ValueError(f"Ambiguous repeated {key} array in {path.name}")
        result[key] = values
    return result


def restarts(path, stop=None):
    current = {}
    last = -1.
    for key, values in arrays(path, STATE):
        if key in current:
            raise ValueError(f"Repeated restart keyword {key}")
        current[key] = values
        if key == "DOUBHEAD":
            day = values[0]
            if day <= last or not isfinite(day):
                raise ValueError("Unordered restart steps")
            if stop is not None and day > stop+1e-8:
                return
            last = day
        if key == "ENDSOL":
            if not {"SEQNUM", "INTEHEAD", "DOUBHEAD", *CELLS.values()} <= current.keys():
                raise ValueError("Incomplete restart solution")
            yield current
            if stop is not None and last >= stop-1e-8:
                return
            current = {}
    if current:
        raise ValueError("Missing ENDSOL at end of restart")


def completions(rst):
    """Open OPM connection rows. Rates are signed production in standard m³/day."""
    h = rst["INTEHEAD"]
    nw, cap = h[16:18]
    ni, _, _, nz = h[24:28]
    ic, _, xc = h[32:35]
    if nw and (ni <= 4 or nz < 1 or ic <= 5 or xc <= 34):
        raise ValueError("Unsupported connection layout")
    result = []
    for w in range(nw):
        name = rst["ZWEL"][w*nz]
        count = rst["IWEL"][w*ni+4]
        if not name or not 0 <= count <= cap:
            raise ValueError("Invalid well or connection count")
        for c in range(count):
            pos = w*cap+c
            iv = rst["ICON"][ic*pos:ic*(pos+1)]
            xv = rst["XCON"][xc*pos:xc*(pos+1)]
            if len(iv) != ic or len(xv) != xc:
                raise ValueError("Truncated connection vector")
            if iv[5] > 0:
                result.append(dict(well=name, ijk=list(iv[1:4]), pressure_bara=xv[34],
                                   rates=list(xv[:3])))
    return result


def summary(base, stop=None):
    """Keep every PARAMS record, including accepted substeps within each report."""
    spec = vectors(base.with_suffix(".SMSPEC"), {"KEYWORDS", "NAMES", "WGNAMES", "UNITS"})
    wells = spec.get("WGNAMES", spec.get("NAMES"))
    names = []
    for key, well, unit in zip(spec["KEYWORDS"], wells, spec["UNITS"], strict=True):
        name = None
        if key == "TIME" or key in FIELD:
            name = key
        elif key in WELL:
            name = key+"_"+well
        if name:
            if name in names:
                raise ValueError(f"Repeated summary vector {name}")
            expected = ("DAYS" if key == "TIME" else "BARSA" if key in ("FPR", "WBHP") else
                        "SM3/DAY" if key.endswith("R") else "SM3")
            if unit.upper() != expected:
                raise ValueError(f"Unexpected units for {name}: {unit}")
        names.append(name)
    reports = []
    for _, values in arrays(base.with_suffix(".UNSMRY"), {"PARAMS"}):
        row = {n: x for n, x in zip(names, values, strict=True) if n}
        if not all(map(isfinite, row.values())) or (reports and row["TIME"] <= reports[-1]["TIME"]):
            raise ValueError("Invalid or unordered summary step")
        if stop is not None and row["TIME"] > stop and at_time([row["TIME"]], stop) is None:
            break
        reports.append(row)
        if stop is not None and at_time([row["TIME"]], stop) is not None:
            break
    return reports


def at_time(values, time):
    """Find an unambiguous timestamp at stored TIME precision. Never interpolate."""
    target = struct.pack(">f", time)
    matches = [k for k in values if struct.pack(">f", k) == target]
    if len(matches) > 1:
        raise ValueError("Ambiguous match at TIME precision")
    return matches[0] if matches else None


def columns(path, keys):
    import numpy as np

    with path.open(encoding="utf8") as stream:
        header = next(csv.reader(stream))
        if len(header) != len(set(header)):
            raise ValueError("Duplicate column name")
        body = np.loadtxt(stream, delimiter=",", usecols=[header.index(k) for k in keys], ndmin=2)
        if not np.isfinite(body).all():
            raise ValueError(f"Nonfinite values in {path.name}")
        return dict(zip(keys, body.T, strict=True))


def ijk(g, dims):
    nx, ny, _ = dims
    return [int(g%nx)+1, int(g//nx%ny)+1, int(g//(nx*ny))+1]


def metrics(ids, model, ref, dims):
    import numpy as np

    if len(ids) != len(model) or len(ids) != len(ref) or not len(ids):
        raise ValueError("Invalid comparison extent")
    delta = np.asarray(model, dtype=float)-np.asarray(ref, dtype=float)
    if not np.isfinite(delta).all():
        raise ValueError("Nonfinite difference")
    i = int(abs(delta).argmax())
    return dict(n=len(ids), bias=float(delta.mean()), mae=float(abs(delta).mean()),
                rms=float(np.sqrt((delta**2).mean())), max_abs=float(abs(delta[i])),
                worst_signed=float(delta[i]), darcy=float(model[i]), flow=float(ref[i]),
                global_id=int(ids[i]), ijk=ijk(ids[i], dims),
                different_at_real=int((np.asarray(model, dtype="f") != np.asarray(ref, dtype="f")).sum()))


def graph_edges(egrid, init, dims):
    """Resolve directed TRANZ to the next active K, and one-based NNC pairs."""
    import numpy as np

    act = np.asarray(egrid["ACTNUM"])
    nx, ny, nz = dims
    n = nx*ny*nz
    if len(act) != n or not np.isin(act, [0, 1]).all():
        raise ValueError("ACTNUM and DIMENS mismatch")
    ids = np.flatnonzero(act)
    x = np.lexsort((ids, ids % (nx*ny)))
    nxt = np.full(n, -1)
    nxt[ids[x[:-1]]] = ids[x[1:]]
    edges, values = [], []
    for name, step in (("TRANX", 1), ("TRANY", nx), ("TRANZ", nx*ny)):
        t = np.asarray(init[name], dtype=float)
        if len(t) == n:
            t = t[ids]
        if len(t) != len(ids) or not np.isfinite(t).all() or (t < 0).any():
            raise ValueError(f"Invalid {name} layout")
        use = t > 0
        a = ids[use]
        b = nxt[a] if name == "TRANZ" else a+step
        if ((b >= n).any() or (b <= a).any() or not act[b].all()
                or (name == "TRANZ" and ((b-a) % step).any())
                or (name != "TRANZ" and (a//(nx if name == "TRANX" else nx*ny) !=
                                         b//(nx if name == "TRANX" else nx*ny)).any())):
            raise ValueError(f"Unexpected {name} endpoint")
        edges.append(a*n+b)
        values.append(t[use])
    a = np.asarray(egrid.get("NNC1", []), dtype=np.int64)-1
    b = np.asarray(egrid.get("NNC2", []), dtype=np.int64)-1
    t = np.asarray(init.get("TRANNNC", []), dtype=float)
    if (not len(a) == len(b) == len(t) or (t < 0).any() or not np.isfinite(t).all()
            or (a < 0).any() or (b < 0).any() or (a >= n).any() or (b >= n).any()
            or (a == b).any() or not act[a].all() or not act[b].all()):
        raise ValueError("Invalid NNC vectors")
    edges.append((np.minimum(a, b)*n+np.maximum(a, b))[t > 0])
    values.append(t[t > 0])
    return ids, np.concatenate(edges), np.concatenate(values)


def graph_compare(grid, egrid, init, dims, out):
    import numpy as np

    nx, ny, nz = dims
    n = nx*ny*nz
    ids, flow_edges, flow_t = graph_edges(egrid, init, dims)
    g = columns(grid/"connections.csv", ["a", "b", "trans"])
    a, b = g["a"], g["b"]
    if (not (a == a.astype(int)).all() or not (b == b.astype(int)).all() or (a == b).any()
            or (g["trans"] <= 0).any() or (np.maximum(a, b) >= n).any() or (np.minimum(a, b) < 0).any()):
        raise ValueError("Invalid Darcy contact")
    darcy_edges = (np.minimum(a, b)*n+np.maximum(a, b)).astype(np.int64)
    if len(np.unique(darcy_edges)) != len(darcy_edges) or len(np.unique(flow_edges)) != len(flow_edges):
        raise ValueError("Parallel edge requires explicit reconciliation")
    common, d, f = np.intersect1d(darcy_edges, flow_edges, return_indices=True)
    low, high = np.divmod(common, n)
    diff = high-low
    gaps = (diff % (nx*ny) == 0) & (diff > nx*ny)
    info = dict(flow_links=len(flow_edges), darcy_links=len(darcy_edges), common=len(common),
                flow_only=len(flow_edges)-len(common), darcy_only=len(darcy_edges)-len(common))
    if info["flow_only"] or info["darcy_only"]:
        rows = []
        for owner, first, second in [("darcy", darcy_edges, flow_edges), ("flow", flow_edges, darcy_edges)]:
            rows.extend(dict(owner=owner, a=int(k//n), b=int(k%n)) for k in np.setdiff1d(first, second))
        save_csv(out/"unpaired-contacts.csv", rows)
    tv, tvref = g["trans"][d], flow_t[f]
    for name, selected in (("all", np.ones(len(low), dtype=bool)), ("bridges", gaps),
                           ("ordinary_k", diff == nx*ny), ("off_layer", (low//(nx*ny) != high//(nx*ny))
                            & (diff % (nx*ny) != 0))):
        if not selected.any():
            continue
        check = metrics(low[selected], tv[selected], tvref[selected], dims)
        idx = np.argmax(abs(tv[selected]-tvref[selected]))
        check["to_ijk"] = ijk(high[selected][idx], dims)
        check["max_relative"] = float(np.max(abs(tv[selected]/tvref[selected]-1)))
        info[name] = check
    if gaps.any():
        save_csv(out/"bridges.csv", [dict(a=int(l), b=int(h), i=ijk(l, dims)[0], j=ijk(l, dims)[1],
                                          k1=ijk(l, dims)[2], k2=ijk(h, dims)[2], darcy=x, flow=y,
                                          difference=x-y) for l,h,x,y in zip(
                                              low[gaps], high[gaps], tv[gaps], tvref[gaps])])
    cells = columns(grid/"cells.csv", ["global", "depth", "edited_pv"])
    addr = cells["global"]
    if (len(addr) != len(np.unique(addr)) or (addr != addr.astype(int)).any()
            or (addr < 0).any() or (addr >= n).any()):
        raise ValueError("Invalid Darcy cell addresses")
    both, d, f = np.intersect1d(cells["global"], ids, return_indices=True)
    info["darcy_cells"], info["flow_cells"], info["common_cells"] = len(cells["global"]), len(ids), len(both)
    for key, tag in [("depth", "DEPTH"), ("edited_pv", "PORV")]:
        ref = np.asarray(init[tag])
        if len(ref) == n:
            ref = ref[ids]
        info[key] = metrics(both, cells[key][d], ref[f], dims)
    return info


def strict_match(times, day):
    matches = [k for k in times if abs(day-k) <= 1e-8]
    if len(matches) > 1:
        raise ValueError("Ambiguous restart timestamp")
    return matches[0] if matches else None


def compare_cells(csv_path, ids, rst, dims):
    import numpy as np

    if list(rst["INTEHEAD"][8:11]) != list(dims) or rst["INTEHEAD"][11] != len(ids):
        raise ValueError("Restart and EGRID extents differ")
    if rst["INTEHEAD"][2] != 1:
        raise ValueError("Expected METRIC restart")
    data = columns(csv_path, ["global", *CELLS])
    order = np.argsort(data["global"])
    if not np.array_equal(data["global"][order], ids):
        raise ValueError(f"Cell addresses differ in {csv_path.name}")
    model = {k: data[k][order] for k in CELLS}
    ref = {k: np.asarray(rst[tag], dtype=float) for k, tag in CELLS.items()}
    for d in (model, ref):
        d["so"] = 1.-d["sw"]-d["sg"]
    values = {k: metrics(ids, model[k], ref[k], dims) for k in model}
    # A solution-gas ratio in a cell containing no oil has no physical meaning.
    oil = (model["so"] > 1e-5) & (ref["so"] > 1e-5)
    if oil.any():
        values["rs_in_oil"] = metrics(ids[oil], model["rs"][oil], ref["rs"][oil], dims)
    return values


def index_completions(rows):
    result = {}
    for r in rows:
        key = (r["well"], *r["ijk"])
        if key in result or len(key) != 4 or len(r["rates"]) != 3:
            raise ValueError(f"Ambiguous completion {key}")
        data = (r["pressure_bara"], *r["rates"])
        if not all(map(isfinite, data)):
            raise ValueError(f"Invalid well values for {key}")
        result[key] = data
    return result


CONN = ("pressure_bara", "oil_sm3_day", "water_sm3_day", "gas_sm3_day")


def paired_completions(day, model, reference, report=None):
    d, f = index_completions(model), index_completions(reference)
    for key in sorted(d.keys() | f.keys()):
        well, i, j, k = key
        status = "darcy_only" if key not in f else "flow_only" if key not in d else "both"
        shut = (report or {}).get("SHUT_"+well, False) if report is not None else None
        row = dict(day=day, well=well, i=i, j=j, k=k, status=status, darcy_shut=shut)
        for index, name in enumerate(CONN):
            row["darcy_"+name] = d[key][index] if key in d else None
            row["flow_"+name] = f[key][index] if key in f else None
            row["delta_"+name] = d[key][index]-f[key][index] if status == "both" else None
        yield row


def exchange_rows(rows):
    """Count component movement in both directions exactly once per well."""
    grouped = defaultdict(list)
    for row in rows:
        grouped[(row["day"], row["well"])].append(row)
    for (day, well), values in sorted(grouped.items()):
        for key in CONN[1:]:
            result = dict(day=day, well=well, phase=key.split("_")[0])
            if "wefac" in values[0]:
                result["wefac"] = values[0]["wefac"]
            for solver in ("darcy", "flow"):
                rates = [r[solver+"_"+key] for r in values if r[solver+"_"+key] is not None]
                production = fsum(x for x in rates if x > 0)
                injection = fsum(-x for x in rates if x < 0)
                for name, amount in zip(("production", "injection", "net", "exchange"),
                                        (production, injection, fsum(rates), min(production, injection)),
                                        strict=True):
                    result[solver+"_"+name] = amount if rates else None
            d, f = result["darcy_exchange"], result["flow_exchange"]
            result["delta_exchange"] = d-f if d is not None and f is not None else None
            yield result


def availability(data):
    """WEFAC applies from the start of a period up to its closing DATES."""
    from . import full_deck, schedule

    dates = [date.fromisoformat(d) for d in full_deck.dates(data)]
    current, periods = {}, []
    for stamp, changes in zip(dates[1:], schedule.intervals(data), strict=True):
        for entry in changes["WEFAC"]:
            well, value, slash = entry.split()
            factor = float(value)
            if slash != "/" or not isfinite(factor) or factor <= 0:
                raise ValueError(f"Invalid WEFAC: {entry}")
            current[well.strip("'")] = factor
        periods.append(((stamp-dates[0]).days, current.copy()))
    return periods


def apply_efficiency(rows, periods):
    """Convert Flow well and connection flow rates to Darcy's effective basis."""
    for row in rows:
        period = next((p for end, p in periods if end >= row["day"]-1e-8), None)
        if period is None or row["day"] <= 0.:
            raise ValueError("Day outside efficiency calendar")
        factor = period.get(row["well"], 1.)
        result = dict(row, wefac=factor)
        if "vector" in row:
            names = [""] if row["vector"] in ("WOPR", "WWPR", "WGPR", "WWIR") else []
        else:
            names = ["_"+k for k in CONN[1:]]
        for suffix in names:
            if row["flow"+suffix] is not None:
                effective = row["flow"+suffix]*factor
                result["flow"+suffix] = effective
                if row["darcy"+suffix] is not None:
                    result["delta"+suffix] = row["darcy"+suffix]-effective
        yield result


def field_rows(day, model, reference):
    for key in FIELD:
        v, q = model.get(key), reference.get(key)
        if v is not None or q is not None:
            yield dict(day=day, vector=key, darcy=v, flow=q,
                       delta=v-q if v is not None and q is not None else None)


def well_rows(day, model, reference):
    names = {k[5:] for row in (model, reference) for k in row if k.startswith("WBHP_")}
    for well in sorted(names):
        for key in WELL:
            name = key+"_"+well
            v, q = model.get(name), reference.get(name)
            if v is not None or q is not None:
                yield dict(day=day, well=well, vector=key, darcy=v, flow=q,
                           delta=v-q if v is not None and q is not None else None)


def balances(matched):
    """Close the ledgers from the first matched valid in-place report forward."""
    initial = {}
    for day, model, reference in matched:
        for phase in "OWG":
            inventory, production = "F"+phase+"IP", "F"+phase+"PT"
            injection = "FWIT" if phase == "W" else None
            if any(inventory not in s or production not in s or s[inventory] <= 0 or
                   (injection and injection not in s) for s in (model, reference)):
                continue
            # Volve has only water injectors. Charge positive production as a withdrawal.
            ledger = [s[inventory]+s[production]-(s[injection] if injection else 0.)
                      for s in (model, reference)]
            first, d, f = initial.setdefault(phase, (day, *ledger))
            yield dict(day=day, start_day=first, component=phase, darcy_sm3=ledger[0]-d,
                       flow_sm3=ledger[1]-f, darcy_scaled=(ledger[0]-d)/d,
                       flow_scaled=(ledger[1]-f)/f)


def worst(series, key):
    paired = [s for s in series if s[key] is not None]
    if not paired:
        return None
    row = max(paired, key=lambda s: abs(s[key]))
    where = {k: row[k] for k in ("day", "well", "i", "j", "k") if k in row}
    return dict(n=len(paired), mae=fsum(abs(s[key]) for s in paired)/len(paired),
                worst_signed=row[key], **where)


def tabulate(matched, out):
    rows = [r for day, d, f in matched for r in field_rows(day, d, f)]
    wells = [r for day, d, f in matched for r in well_rows(day, d, f)]
    ledgers = list(balances(matched))
    for name, data in (("field", rows), ("wells", wells), ("balance", ledgers)):
        if data:
            save_csv(out/f"{name}.csv", data)
    result = {}
    for name, data in (("field", rows), ("wells", wells)):
        result[name] = {k: worst([r for r in data if r["vector"] == k], "delta")
                        for k in sorted({r["vector"] for r in data})}
    result["balance"] = {c: {s: worst([r for r in ledgers if r["component"] == c], s+"_sm3")
                            for s in ("darcy", "flow")} for c in "OWG"}
    return result


def snapshots(directory, initial, final, end):
    result = {}
    if directory:
        for path in directory.glob("day-*.csv"):
            day = float(path.stem[4:])
            if day in result or day < 0 or not isfinite(day):
                raise ValueError("Invalid snapshot time")
            result[day] = path
    if initial:
        result.setdefault(0., initial)
    if final:
        if end is None:
            raise ValueError("Need history or --days for final cell export")
        result.setdefault(end, final)
    return result


def history_segments(path, extensions):
    """Append checkpoint output in chronological order, without rebasing totals."""
    if not path:
        if extensions:
            raise ValueError("Need a starting history to extend")
        return {}, {}
    result = json.loads(path.read_text())
    states = {}
    for endpoint in extensions:
        part = path.with_name(f"{path.stem}-{endpoint}.json")
        history = json.loads(part.read_text())
        reports = history["reports"]
        if not reports or not result["reports"] or reports[0]["TIME"] <= result["reports"][-1]["TIME"]:
            raise ValueError("Overlapping or empty checkpoint histories")
        if abs(reports[-1]["TIME"]-endpoint) > 1e-8:
            raise ValueError("Wrong continuation endpoint")
        if (result["initial"] != history["initial"] or result["active"] != history["active"] or
                ("metal_products" in result) != ("metal_products" in history)):
            raise ValueError("Inconsistent grid, inventory or backend after restart")
        extra = snapshots(part.with_name(part.stem+"-states"), None, None, None)
        if any(strict_match([r["TIME"] for r in reports], t) is None for t in extra):
            raise ValueError("Snapshot outside checkpoint segment")
        states.update(extra)
        for name in ("accepted", "rejected", "newton", "linear", "simulation_s", "gpu_assemblies",
                     "gpu_updates", "metal_products", "metal_retries"):
            if name in result:
                result[name] += history[name]
        for name in ("max_balance", "max_cnv"):
            if name in result:
                result[name] = max(result[name], history[name])
        result["inventory_error"] = history["inventory_error"]
        result["reports"].extend(reports)
    return result, states


def compare(args):
    import numpy as np

    base, grid, out = args.flow, args.grid, args.output
    out.mkdir(parents=True, exist_ok=True)
    dims = read(grid, "summary.json")["dims"]
    history, extra = history_segments(args.history, getattr(args, "extend", ()))
    reports = history.get("reports", [])
    last = reports[-1]["TIME"] if reports else None
    cap = args.days if args.days is not None else last
    darcy = {}
    for row in reports:
        day = row["TIME"]
        if not isfinite(day) or (darcy and day <= next(reversed(darcy))):
            raise ValueError("Invalid Darcy report order")
        if cap is None or day <= cap+1e-8:
            darcy[day] = row
    snapshots_by_day = snapshots(args.snapshots, args.initial, args.cells, last if last is not None else cap)
    if extra.keys() & snapshots_by_day.keys() - {last}:
        raise ValueError("Duplicate state across checkpoint segments")
    snapshots_by_day.update(extra)
    if not darcy and cap is None and snapshots_by_day:
        cap = max(snapshots_by_day)
    egrid = vectors(base.with_suffix(".EGRID"), GRID)
    init = vectors(base.with_suffix(".INIT"), INIT)
    audit = dict(label=args.label, days_requested=cap,
                 graph=graph_compare(grid, egrid, init, dims, out),
                 backend={k: history[k] for k in ("accepted", "rejected", "gpu_assemblies",
                          "gpu_updates", "max_cnv", "max_balance", "inventory_error", "metal_products",
                          "metal_retries", "simulation_s", "newton", "linear") if k in history})
    prt = base.with_suffix(".PRT")
    if prt.is_file():
        counts = re.findall(r"(\d+) pinch-out connections generated", prt.read_text(errors="replace"))
        audit["pinch_message"] = list(map(int, counts))
    ids = np.flatnonzero(egrid["ACTNUM"])
    summary_by_day = {}
    if base.with_suffix(".UNSMRY").is_file():
        summary_by_day = {r["TIME"]: r for r in summary(base, cap)}
    matched, cell_rows, connection_rows, timeline, endpoints = [], [], [], [], []
    seen, paired = set(), set()
    restart = base.with_suffix(".UNRST")
    if restart.is_file():
        for rst in restarts(restart, cap):
            day = rst["DOUBHEAD"][0]
            when = strict_match(darcy, day)
            sample = strict_match(snapshots_by_day, day)
            stamp = at_time(summary_by_day, day)
            if day > 0:
                endpoints.append(day)
            if stamp is not None:
                if stamp in seen:
                    raise ValueError("Repeated summary assignment")
                seen.add(stamp)
            if sample is not None:
                values = compare_cells(snapshots_by_day[sample], ids, rst, dims)
                for key, result in values.items():
                    i, j, k = result.pop("ijk")
                    cell_rows.append(dict(day=day, field=key, **result, i=i, j=j, k=k))
            d = darcy.get(when)
            if d is not None:
                paired.add(when)
                if stamp is not None and day > 0:
                    matched.append((day, d, summary_by_day[stamp]))
            conn = d.get("completions") if d is not None else None
            if conn is not None and day > 0:
                connection_rows.extend(paired_completions(day, conn, completions(rst), d))
            timeline.append(dict(day=day, sequence=rst["SEQNUM"][0], summary=stamp is not None,
                                 darcy=d is not None, cells=sample is not None, completions=conn is not None))
    # Summary vectors can exist on accepted substeps without a full restart.
    for stamp, r in summary_by_day.items():
        if stamp in seen or stamp == 0:
            continue
        when = at_time(darcy, stamp)
        if when is not None:
            if when in paired:
                raise ValueError("Reused Darcy step")
            paired.add(when)
            matched.append((when, darcy[when], r))
        timeline.append(dict(day=stamp, sequence=None, summary=True, darcy=when is not None,
                             cells=False, completions=False))
    matched.sort(key=lambda x: x[0])
    timeline.sort(key=lambda s: s["day"])
    audit.update(tabulate(matched, out))
    audit.update(flow_endpoints=len([s for s in timeline if s["day"] > 0]),
                 darcy_endpoints=len([d for d in darcy if d > 0]),
                 unmatched_darcy=[d for d in darcy if d > 0 and d not in paired],
                 unmatched_flow=[r["day"] for r in timeline if r["day"] > 0 and not r["darcy"]],
                 paired_summary=len(matched), paired_cell_states=sum(t["cells"] for t in timeline),
                 paired_completion_steps=sum(t["completions"] for t in timeline if t["day"] > 0))
    for day in audit["unmatched_darcy"]:
        timeline.append(dict(day=day, sequence=None, summary=False, darcy=True, cells=False, completions=False))
    timeline.sort(key=lambda s: s["day"])
    for name, data in (("coverage", timeline), ("cells", cell_rows), ("completions", connection_rows)):
        if data:
            save_csv(out/f"{name}.csv", data)
    if endpoints:
        (out/"endpoints.txt").write_text("".join(f"{day}\n" for day in endpoints))
    audit["cells"] = {key: max([s for s in cell_rows if s["field"] == key], key=lambda s: s["max_abs"])
                      for key in sorted({r["field"] for r in cell_rows})}
    audit["connections"] = {name: worst(connection_rows, "delta_"+name) for name in CONN}
    audit["connection_counts"] = {name: sum(r["status"] == name for r in connection_rows)
                                  for name in ("both", "flow_only", "darcy_only")}
    for key in ("flow", "darcy"):
        unmatched = [r for r in connection_rows if r["status"] == key+"_only"]
        audit["connection_counts"][key+"_only_nonzero_rate"] = sum(
            any(r[key+"_"+rate] != 0. for rate in CONN[1:]) for r in unmatched)
    audit["connection_counts"]["flow_only_darcy_shut"] = sum(
        r["status"] == "flow_only" and r["darcy_shut"] for r in connection_rows)
    if getattr(args, "schedule", None) and matched:
        periods = availability(args.schedule.read_bytes())
        wells = list(apply_efficiency((r for day, d, f in matched for r in well_rows(day, d, f)), periods))
        effective = list(apply_efficiency(connection_rows, periods))
        for name, data in (("wells", wells), ("completions", effective), ("exchange", list(exchange_rows(effective)))):
            if data:
                save_csv(out/("effective-"+name+".csv"), data)
        audit["effective_connections"] = {k: worst(effective, "delta_"+k) for k in CONN}
        audit["effective_wells"] = {k: worst([r for r in wells if r["vector"] == k], "delta") for k in WELL}
    save_json(out/"grid.json", audit["graph"])
    save_json(out/"summary.json", audit)
    if (grid/"columns.csv").is_file() and "bridges" in audit["graph"]:
        grid_figure(out, grid, audit)
    if matched:
        history_figure(out, audit, timeline, cell_rows, connection_rows, matched)
    if connection_rows:
        exchanges = list(exchange_rows(connection_rows))
        save_csv(out/"exchange.csv", exchanges)
        if audit["connections"]["oil_sm3_day"]:
            crossflow_figure(out, audit, exchanges, connection_rows)
    return audit


def page(path, title, subtitle, pieces):
    body = "".join(pieces)
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="680" viewBox="0 0 1200 680">
    <title>{escape(title)}</title>
    <rect width="1200" height="680" fill="#fffef9"/>
    <g font-family="Arial, sans-serif">
    {label(50, 36, 'R U M B A L     /     V O L V E     •     D A R C Y   ×   O P M   F L O W', 13, SEA, bold=True)}
    <text x="49" y="84" font-family="Georgia, serif" font-size="38" fill="{INK}">{escape(title)}</text>
    {label(50, 115, subtitle, 17, FAINT)}
    {body}
    {line(50, 632, 1150, 632)}
    {label(50, 658, 'Equinor and Volve partners    •    Grid adapted from dabiged / Volve2OPM (CC BY-NC-SA 4.0)    •    See flow_compare.md for methods and scope.', 14, FAINT)}
    </g></svg>"""
    path.write_text(svg, encoding="utf8")


def grid_figure(out, grid, audit):
    g, data = audit["graph"], table(out/"bridges.csv")
    count = Counter((int(r["i"]), int(r["j"])) for r in data)
    xy = [(int(r["i"]), int(r["j"])) for r in table(grid/"columns.csv")]
    lo, hi = [min(v) for v in zip(*xy)], [max(v) for v in zip(*xy)]
    scale = min(574/(hi[0]-lo[0]+1), 380/(hi[1]-lo[1]+1))

    def x(i):
        return 85 + (i-lo[0])*scale

    def y(j):
        return 178 + (j-lo[1])*scale

    blocks = [f'M{x(i)-scale/2:.1f} {y(j)-scale/2:.1f}h{scale:.1f}v{scale:.1f}h-{scale:.1f}z'
              for i, j in xy]
    parts = [f'<path d="{"".join(blocks)}" fill="#dae5e4"/>']
    for i in range((lo[0]+9)//10*10, hi[0]+1, 10):
        parts.append(label(x(i), 161, i, 13, FAINT, "middle"))
    for j in range((lo[1]+9)//10*10, hi[1]+1, 10):
        parts.append(label(65, y(j)+4, j, 13, FAINT, "end"))
    parts.extend([label(58, 155, "I", 15, INK, bold=True), label(36, 183, "J", 15, INK, bold=True)])
    for (i, j), n in sorted(count.items(), key=lambda r: r[1]):
        color, radius = (SEA, 3.7) if n == 1 else (ORANGE, 5.2)
        parts.append(f'<circle cx="{x(i):.2f}" cy="{y(j):.2f}" r="{radius}" fill="{color}" stroke="#fffef9"/>')
    for cx, color, desc in [(85, SEA, "One bridge"), (239, ORANGE, "Multiple bridges")]:
        parts += [f'<circle cx="{cx}" cy="590" r="5" fill="{color}"/>', label(cx+12, 595, desc, 16)]
    parts += [label(442, 595, "Active columns in grey", 16, FAINT)]
    for idx, (name, value) in enumerate([
        ("Active cells in common", g["common_cells"]), ("Shared positive connections", g["common"]),
        ("Unpaired connections", g["flow_only"]+g["darcy_only"]),
        ("Vertical links skipping inactive cells", g["bridges"]["n"]),
        ("Columns with a vertical skip", len(count)),
        ("Off-layer lateral connections", g.get("off_layer", {}).get("n", 0)),
        ("Coefficients unequal at REAL precision", g["all"]["different_at_real"]),
    ]):
        top = 173+49*idx
        parts += [label(718, top, name, 16), label(1148, top, f"{value:,}", 19, SEA, "end", True),
                  line(718, top+15, 1148, top+15)]
    worst = g["all"]["max_relative"]
    parts += [label(718, 527, f"Maximum relative difference in T   {worst:.2e}", 16, bold=True),
              label(718, 564, "Vertical links follow TRANZ to the next active K.", 16, FAINT),
              label(718, 590, "NNC endpoints are read from the exported grid.", 16, FAINT)]
    messages = audit.get("pinch_message")
    subtitle = (f"Flow reports {messages[0]} generated pinch-out connections. " if messages else "")
    subtitle += "The map shows every shared vertical link spanning at least one inactive layer."
    page(out/"grid.svg", "Vertical connectivity in the exported grid", subtitle, parts)


def history_figure(out, audit, timeline, cells, connections, matched):
    """Each dot is a matched endpoint. Do not connect across missing observations."""
    parts = []
    end = max(r["day"] for r in timeline)
    plots = []
    for key, title, mult in (("pressure", "Cell oil pressure  ·  bar", 1.),
                             ("sw", "Water saturation  ·  percentage points", 100.)):
        plots.append((title, {r["day"]: r["max_abs"]*mult for r in cells if r["field"] == key}, SEA))
    oil = {}
    for r in connections:
        if r["status"] == "both":
            t = r["day"]
            oil[t] = max(oil.get(t, 0), abs(r["delta_oil_sm3_day"]))
    plots.append(("Completion oil rate  ·  Sm³/day", oil, ORANGE))
    plots.append(("Field pressure  ·  bar", {day: abs(d["FPR"]-f["FPR"])
                                         for day, d, f in matched if "FPR" in d and "FPR" in f}, ORANGE))
    for panel, (title, points, color) in enumerate(plots):
        left, top = 104+574*(panel % 2), 184+221*(panel//2)
        width, height = 467, 119
        parts.append(label(left-50, top-25, title, 17, INK, bold=True))
        if not points:
            parts.append(label(left, top+height/2, "No paired observations", 17, FAINT))
            continue
        peak_day = max(points, key=points.get)
        peak = points[peak_day]
        ceiling = peak*1.12 or 1.
        parts.append(label(left+width, top-25, f"peak {peak:.3g}", 16, color, "end", True))
        for step in (0., .5, 1.):
            y = top+(1.-step)*height
            parts += [line(left, y, left+width, y), label(left-9, y+4, f"{ceiling*step:.3g}", 13, FAINT, "end")]
        for step in range(5):
            x = left+width*step/4
            parts.append(label(x, top+height+21, f"{end*step/4:g}", 13, FAINT, "middle"))
        for day, value in sorted(points.items()):
            x, y = left+width*day/end, top+height*(1.-value/ceiling)
            parts += [line(x, top+height-0.5, x, y, color, 1.6),
                      f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="{color}" stroke="#fffef9">'
                      f'<title>Day {day:g}  •  {value:.6g}</title></circle>']
    parts += [label(600, 576, "Elapsed time in days", 15, FAINT, "middle"),
              label(50, 611, f'{audit["paired_summary"]} of {audit["flow_endpoints"]} Flow steps matched'
                    f'    •    {len(audit["unmatched_darcy"])} additional Darcy steps'
                    f'    •    {audit["connection_counts"]["both"]:,} paired completion rows'
                    f'    •    {audit["paired_cell_states"]} cell snapshots', 16, INK)]
    page(out/"comparison.svg", f'{audit["label"]} vs OPM Flow through day {end:g}',
         "Absolute differences at matched times. Cell and raw completion panels show the largest difference at each time.", parts)




def crossflow_figure(out, audit, exchanges, rows):
    worst_oil = audit["connections"]["oil_sm3_day"]
    day, well = worst_oil["day"], worst_oil["well"]
    exchange, = [r for r in exchanges if r["phase"] == "oil" and r["day"] == day and r["well"] == well]
    selected = sorted((r for r in rows if r["day"] == day and r["well"] == well),
                      key=lambda r: (r["k"], r["j"], r["i"]))
    parts = []
    for pos, (source, heading) in enumerate([("darcy", audit["label"]), ("flow", "OPM Flow")]):
        rates = [r[source+"_oil_sm3_day"] for r in selected]
        peak = max(abs(v) for v in rates if v is not None) or 1.
        x0, y0, w = 112, 254+217*pos, 646/len(rates)
        parts += [label(51, y0-86, heading, 18, bold=True),
                  label(758, y0-86, "Oil rate  ·  Sm³/day", 15, FAINT, "end")]
        for sign in [1, 0, -1]:
            y = y0-sign*65
            parts += [line(x0, y, 758, y), label(102, y+5, f"{sign*peak:.3g}", 14, FAINT, "end")]
        for index, (rate, r) in enumerate(zip(rates, selected, strict=True)):
            x = x0+(index+.5)*w
            if rate is None:
                parts.append(label(x, y0+4, "×", 14, FAINT, "middle"))
            else:
                y = y0-65*rate/peak
                color = SEA if rate > 0 else ORANGE
                parts.append(f'<rect x="{x-w*.39:.2f}" y="{min(y0, y):.2f}" width="{.78*w:.2f}"'
                             f' height="{abs(y-y0):.3f}" fill="{color}"><title>'
                             f'I {r["i"]}   J {r["j"]}   K {r["k"]}   •   {rate:.5g} Sm³/day</title></rect>')
            if index % ((len(selected)+12)//13) == 0:
                parts.append(label(x, y0+84, r["k"], 13, FAINT, "middle"))
        parts += [label(103, y0+84, "K", 13, FAINT, "end", True)]
        for n, (key, desc, color) in enumerate((("production", "Into well", SEA),
                                               ("injection", "Into formation", ORANGE),
                                               ("exchange", "Crossflow", INK),
                                               ("net", "Net production", INK))):
            y = y0-50+35*n
            value = exchange[source+"_"+key]
            parts += [label(829, y, desc, 17, color), label(1140, y, f"{value:.4g}", 18, color, "end", True),
                      line(829, y+10, 1140, y+10)]
    parts += [label(50, 607, "Each bar represents one completion, ordered by K then J and I. The two panels use different vertical scales.", 16, FAINT)]
    page(out/"crossflow.svg", f"Oil exchange inside {well} on day {day:g}",
         "Raw rates as exported. Flow reports nominal rates and Darcy includes well efficiency. Crossflow is the smaller gross rate.", parts)


def peer_rows(rows):
    """Rename sides for direct Metal minus CPU comparison."""
    return [{k.replace("darcy", "metal").replace("flow", "cpu"):
             (v.replace("darcy", "metal").replace("flow", "cpu") if k == "status" else v)
             for k, v in r.items()} for r in rows]


def parity(args):
    """Use raw snapshots and reports on Flow days. Never subtract extrema."""
    import numpy as np
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    dims = read(args.grid, "summary.json")["dims"]
    ids = np.flatnonzero(vectors(args.flow.with_suffix(".EGRID"), {"ACTNUM"})["ACTNUM"])
    reports, states = {}, {}
    for solver in ("cpu", "metal"):
        combined, extra = history_segments(args.parity/(solver+".json"), getattr(args, "extend", ()))
        history = combined["reports"]
        if not history or any(not isfinite(s["TIME"]) for s in history) or any(
                s["TIME"] >= t["TIME"] for s, t in zip(history, history[1:])):
            raise ValueError(f"Missing or invalid {solver} reports")
        reports[solver] = {s["TIME"]: s for s in history}
        states[solver] = snapshots(args.parity/(solver+"-states"), None, None, None)
        if extra.keys() & states[solver].keys():
            raise ValueError("Duplicate state across checkpoint segments")
        states[solver].update(extra)
    end = min(max(steps) for steps in reports.values())
    if args.days is not None:
        end = min(end, args.days)
    cells, conns, wells, field, coverage = [], [], [], [], []
    for rst in restarts(args.flow.with_suffix(".UNRST"), end):
        day = rst["DOUBHEAD"][0]
        if day == 0:
            continue
        pair = {s: reports[s].get(strict_match(reports[s], day)) for s in reports}
        paths = {s: states[s].get(strict_match(states[s], day)) for s in states}
        coverage.append(dict(day=day, cpu=pair["cpu"] is not None, metal=pair["metal"] is not None,
                             cells=all(paths.values()), completions=all(
                                 d is not None and "completions" in d for d in pair.values())))
        if coverage[-1]["cells"]:
            cpu = columns(paths["cpu"], ["global", *CELLS])
            order = np.argsort(cpu["global"])
            if not np.array_equal(cpu["global"][order], ids):
                raise ValueError(f"CPU snapshot address mismatch on day {day:g}")
            ref = {tag: cpu[k][order] for k, tag in CELLS.items()}
            ref["INTEHEAD"] = rst["INTEHEAD"]
            for key, values in compare_cells(paths["metal"], ids, ref, dims).items():
                i, j, k = values.pop("ijk")
                cells.append(dict(day=day, field=key, **values, i=i, j=j, k=k))
        if pair["cpu"] is not None and pair["metal"] is not None:
            field.extend(field_rows(day, pair["metal"], pair["cpu"]))
            wells.extend(well_rows(day, pair["metal"], pair["cpu"]))
            if coverage[-1]["completions"]:
                conns.extend(paired_completions(day, pair["metal"]["completions"],
                                               pair["cpu"]["completions"], pair["metal"]))
    cells, conns = peer_rows(cells), peer_rows(conns)
    for name, data in [("cells", cells), ("completions", conns), ("field", peer_rows(field)),
                       ("wells", peer_rows(wells)), ("coverage", coverage)]:
        if data:
            save_csv(out/(name+".csv"), data)
    audit = dict(difference="Metal minus CPU", flow_steps=len(coverage),
                 paired_cells=sum(r["cells"] for r in coverage),
                 paired_completions=sum(r["completions"] for r in coverage),
                 cells={k: max((s for s in cells if s["field"] == k), key=lambda s: s["max_abs"])
                        for k in sorted({s["field"] for s in cells})},
                 connections={k: worst(conns, "delta_"+k) for k in CONN},
                 field={k: worst([r for r in field if r["vector"] == k], "delta") for k in FIELD},
                 wells={k: worst([r for r in wells if r["vector"] == k], "delta") for k in WELL})
    save_json(out/"summary.json", audit)
    return audit



def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--flow", type=Path, default=Path("target/volve/flow/VOLVE"))
    p.add_argument("--grid", type=Path, default=Path("target/volve/fullgrid"))
    p.add_argument("--initial", type=Path)
    p.add_argument("--history", type=Path, help="Darcy JSON stdout, using --completion-history")
    p.add_argument("--snapshots", type=Path, help="Directory of day-*.csv files")
    p.add_argument("--schedule", type=Path, help="Volve schedule.inc for effective rate comparisons with WEFAC")
    p.add_argument("--cells", type=Path, help="Darcy final snapshot")
    p.add_argument("--days", type=float, help="Stop reading after this many days")
    p.add_argument("--label", default="Darcy CPU")
    p.add_argument("--output", type=Path, default=Path("output/volve-flow"))
    p.add_argument("--parity", type=Path, help="Directory with raw CPU and Metal histories and states")
    p.add_argument("--extend", type=int, action="append", default=[],
                   help="Append <name>-DAY.json and <name>-DAY-states, repeat in order")
    args = p.parse_args()
    if args.parity:
        audit = parity(args)
        print(args.output, "paired CPU/Metal snapshots", audit["paired_cells"])
        return
    audit = compare(args)
    print(args.output, "paired summary, cell and completion counts",
          audit["paired_summary"], audit["paired_cell_states"], audit["paired_completion_steps"])


if __name__ == "__main__":
    main()
