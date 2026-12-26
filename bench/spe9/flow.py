"""Read matched SPE9 Flow 2024.10 restarts and check the adaptive clock.

The summary files store single precision values. Use them to cross-check the
replay, then compare the double precision UNRST records to Darcy. Offsets are
zero-based indices from opm-common's output/eclipse/VectorItems headers.
"""
from functools import lru_cache
import math
from pathlib import Path
import runpy
import struct


@lru_cache(maxsize=1)
def _reader():
    # Import only for live runs. Avoid adding another project's bench package
    # to sys.path or colliding with a module called "run".
    path = Path(__file__).resolve().parents[2] / "native/vendor/darcy/bench/flow/run.py"
    return runpy.run_path(str(path))["arrays"]


def _arrays(path):
    return _reader()(path)


# The pinned SPE9 grid is fully active. Each producer occupies a different
# row, with a fixed I coordinate and three completions in K=2,3,4.
_PRODUCER_I = (5, 8, 11, 10, 12, 4, 8, 14, 11, 12, 10, 5, 8, 11, 13, 15, 11,
               12, 5, 8, 11, 15, 12, 10, 17)
_CELLS = {f"PRODU{j + 2}": [i + 24*j + 600*k for k in (1, 2, 3)]
          for j, i in enumerate(_PRODUCER_I)}
_CELLS["INJE1"] = [6600, 7200, 7800, 8400, 9000]
_INVENTORIES = ("FIPOIL", "FIPWAT", "FIPGAS")
_CELLDATA = ("PRESSURE", "SWAT", "SGAS", "RS", *_INVENTORIES)
_RESTART = {"SEQNUM", "INTEHEAD", "DOUBHEAD", "ZWEL", "IWEL", "XWEL",
            "ICON", "XCON", *_CELLDATA}
_FIELD = {"FOPR", "FWPR", "FGPR", "FOPT", "FWPT", "FGPT", "FWIT",
          "FOIP", "FWIP", "FGIP", "FWIR"}
_WELL = {"WBHP", "WWIR", "WWPR", "WOPR", "WGPR"}


def _summary(folder):
    spec = dict(_arrays(Path(folder) / "SPE9.SMSPEC"))
    names = spec.get("WGNAMES", spec.get("NAMES"))
    if names is None:
        raise ValueError("missing well names in SPE9.SMSPEC")
    keys = list(zip(spec["KEYWORDS"], names, spec["NUMS"], spec["UNITS"], strict=True))
    if len(set(keys)) != len(keys) or spec["KEYWORDS"].count("TIME") != 1:
        raise ValueError("missing TIME or duplicate Flow summary column")
    index = spec["KEYWORDS"].index("TIME")
    if keys[index][3] != "DAYS":
        raise ValueError("expected Flow summary times in days")
    if _FIELD - set(spec["KEYWORDS"]):
        raise ValueError("missing SPE9 field summary vectors")
    for vector in _WELL:
        if {w for k, w, _, _ in keys if k == vector} != _CELLS.keys():
            raise ValueError(f"missing SPE9 {vector} summary vectors")
    rows = {}
    last = 0.
    for key, values in _arrays(Path(folder) / "SPE9.UNSMRY"):
        # Include every adaptive substep, including those without SEQHDR.
        if key == "PARAMS":
            if len(values) != len(keys) or not all(map(math.isfinite, values)) or values[index] <= last:
                raise ValueError("invalid or non-increasing SPE9 summary record")
            last = values[index]
            rows[last] = dict(zip(keys, values))
    if not set(range(10, 901, 10)).issubset(rows) or last != 900.:
        raise ValueError("missing SPE9 report boundary or incorrect final day")
    return rows


def check_summary(baseline_folder, matched_folder):
    """Maximum absolute replay discrepancy by vector, over all dates and wells."""
    baseline, matched = _summary(baseline_folder), _summary(matched_folder)
    if baseline.keys() != matched.keys():
        raise ValueError("adaptive and replayed Flow clocks differ")
    errors = {}
    for day, ref in baseline.items():
        current = matched[day]
        if current.keys() != ref.keys():
            raise ValueError("adaptive and replayed Flow summary columns differ")
        for col, value in ref.items():
            key = col[0]
            errors[key] = max(errors.get(key, 0.), abs(current[col] - value))
    return errors


def _records(path):
    record = {}
    for name, values in _arrays(path):
        if name == "SEQNUM" and record:
            yield record
            record = {}
        if name in _RESTART:
            if name in record or (not record and name != "SEQNUM"):
                raise ValueError(f"unexpected restart array {name}")
            record[name] = values
    if record:
        yield record


def check_restarts(baseline_folder, matched_folder):
    """Compare all shared report dates at the adaptive run's output precision.

    Baseline restart fields are REAL for the grid and DOUB for XWEL/XCON.
    The forced replay uses DOUB for all six. Compare bit patterns in that
    original format and also retain the actual absolute rounding differences.
    """
    baseline = _records(Path(baseline_folder) / "SPE9.UNRST")
    replay = _records(Path(matched_folder) / "SPE9.UNRST")
    timeline = [0., *_summary(baseline_folder)]
    counts, maxima = {}, {}
    reports = 0
    for index, (day, current) in enumerate(zip(timeline, replay, strict=True)):
        if current["SEQNUM"] != (index,) or current["DOUBHEAD"][0] != day:
            raise ValueError(f"replay restart clock mismatch on day {day}")
        if day % 10:
            continue
        ref = next(baseline, None)
        if ref is None or ref["SEQNUM"] != (reports,) or ref["DOUBHEAD"][0] != day:
            raise ValueError(f"adaptive restart clock mismatch on day {day}")
        reports += 1
        sizes = dict.fromkeys(_CELLDATA[:4], 9000)
        if day:
            h = ref["INTEHEAD"]
            sizes.update(XWEL=h[16]*h[26], XCON=h[16]*h[17]*h[34])
        for key, n in sizes.items():
            a, b = ref.get(key, ()), current.get(key, ())
            if n <= 0 or len(a) != n or len(b) != n or not all(map(math.isfinite, b)):
                raise ValueError(f"missing or invalid {key} on day {day}")
            fmt = f">{n}" + ("d" if key.startswith("X") else "f")
            if struct.pack(fmt, *a) != struct.pack(fmt, *b):
                raise ValueError(f"adaptive and replayed {key} differ on day {day}")
            counts[key] = counts.get(key, 0) + n
            maxima[key] = max(maxima.get(key, 0.), max(abs(x-y) for x, y in zip(a, b)))
    if next(baseline, None) is not None:
        raise ValueError("unexpected extra adaptive restart")
    return dict(snapshots=reports, values=counts, max_abs=maxima)


def _wells(record, h):
    if h[16] != 26 or h[17] != 5:
        raise ValueError("expected 26 SPE9 wells with up to five connections each")
    n, slots = h[16], h[16] * h[17]
    for key, stride, rows, minimum in [
        ("ZWEL", h[27], n, 1), ("IWEL", h[24], n, 5), ("XWEL", h[26], n, 25),
        ("ICON", h[32], slots, 6), ("XCON", h[34], slots, 35),
    ]:
        if stride < minimum or len(record.get(key, ())) != stride * rows:
            raise ValueError(f"invalid SPE9 {key} dimensions")
    wells = {}
    for i in range(n):
        name = record["ZWEL"][i * h[27]]
        count = record["IWEL"][i * h[24] + 4]
        if name in wells or name not in _CELLS or count != len(_CELLS[name]):
            raise ValueError(f"unexpected well or number of connections in {name}")
        injector = name == "INJE1"
        # XWEL and XCON use negative rates for injection. Preserve any flow
        # opposite to the declared direction instead of taking magnitudes.
        sign = -1 if injector else 1
        x = record["XWEL"][i*h[26]:(i+1)*h[26]]
        bhp = x[6]
        rate = [sign*q for q in x[:3]]
        total = list(x[22:25] if injector else x[18:21])
        if not all(map(math.isfinite, [bhp, *rate, *total])) or bhp <= 0.:
            raise ValueError(f"invalid XWEL in {name}")
        perfs = []
        for j in range(count):
            slot = i*h[17] + j
            icon = record["ICON"][slot*h[32]:(slot+1)*h[32]]
            a, b, c = icon[1:4]
            if not (1 <= a <= 24 and 1 <= b <= 25 and 1 <= c <= 15 and icon[5] > 0):
                raise ValueError(f"invalid or closed connection in {name}")
            block = a + 24*(b - 1) + 600*(c - 1)
            q = record["XCON"][slot*h[34]:(slot+1)*h[34]]
            if not all(map(math.isfinite, [*q[:3], q[34]])) or q[34] <= 0.:
                raise ValueError(f"invalid XCON in {name}")
            perfs.append(dict(block=block, head=q[34] - bhp, rate=[sign*v for v in q[:3]]))
        perfs.sort(key=lambda p: p["block"])
        if [p["block"] for p in perfs] != _CELLS[name]:
            raise ValueError(f"unexpected connection geometry in {name}")
        wells[name] = dict(bhp=bhp, injector=injector, rate=rate, cumulative=total,
                           completions=perfs)
    return wells


def _step(record, index, day, dt):
    h = record.get("INTEHEAD", ())
    if len(h) < 35 or h[2] != 2 or tuple(h[8:12]) != (24, 25, 15, 9000):
        raise ValueError("expected FIELD units and 9000 active SPE9 blocks")
    if tuple(record["SEQNUM"]) != (index,) or record.get("DOUBHEAD", ())[:1] != (day,):
        raise ValueError(f"restart and summary clocks disagree at day {day}")
    for key in _CELLDATA:
        if len(record.get(key, ())) != 9000 or not all(map(math.isfinite, record[key])):
            raise ValueError(f"missing or invalid {key} array on day {day}")
    blocks = []
    data = (record[key] for key in _CELLDATA[:4])
    for g, (p, sw, sg, rs) in enumerate(zip(*data), 1):
        # Preserve Flow's raw saturation undershoots for the diagnostics.
        # At default tolerances some converged SGAS values are negative.
        if p <= 0 or rs < 0:
            raise ValueError(f"invalid state in block {g} on day {day}")
        blocks.append((g, p, sw, sg, rs, 0.))
    inventory = [math.fsum(record[k]) for k in _INVENTORIES]
    wells = _wells(record, h) if index else {}

    def field(injector, key):
        return [math.fsum(w[key][c] for w in wells.values() if w["injector"] == injector)
                for c in range(3)]

    return dict(backend="flow", day=day, dt=dt, blocks=blocks, wells=wells,
                inventory=inventory, production=field(False, "rate"), injection=field(True, "rate"),
                produced=field(False, "cumulative"), injected=field(True, "cumulative"))


def _crosscheck(step, summary):
    # Independent binary records guard against incorrect units, well strides,
    # signs or pressure offsets. Allow one single precision rounding error.
    for (k, name, num, _), value in summary.items():
        if k == "WBHP":
            x = step["wells"][name]["bhp"]
        elif k in _WELL:
            well = step["wells"][name]
            x = well["rate"]["OWG".index(k[1])] if well["injector"] == (k[2] == "I") else 0.
        elif k in ("BPR", "BWSAT", "BGSAT"):
            x = step["blocks"][num-1][{"BPR": 1, "BWSAT": 2, "BGSAT": 3}[k]]
        elif k in _FIELD:
            group = {"IP": "inventory", "PR": "production", "IR": "injection",
                     "PT": "produced", "IT": "injected"}[k[2:]]
            x = step[group]["OWG".index(k[1])]
        else:
            continue
        if not math.isclose(x, value, rel_tol=2**-24, abs_tol=1e-10):
            raise ValueError(f"restart and summary disagree for {k} {name} on day {step['day']}")


def read(folder: Path):
    """Yield the initial state and one FIELD record per accepted Flow interval."""
    summary = _summary(folder)
    timeline = [0., *summary]
    last = 0.
    records = _records(Path(folder) / "SPE9.UNRST")
    for i, (day, record) in enumerate(zip(timeline, records, strict=True)):
        step = _step(record, i, day, day-last)
        if i:
            _crosscheck(step, summary[day])
        yield step
        last = day


def checked_steps(folder, allow_crossflow=True):
    # IWEL fields from opm-common/output/eclipse/VectorItems/well.hpp.
    # Compare the active mode reported by Flow with Darcy's active limit.
    records = _records(folder / "SPE9.UNRST")
    for s, row in zip(read(folder), records, strict=True):
        h = row["INTEHEAD"]
        for i in range(h[16]):
            name = row["ZWEL"][i*h[27]]
            iw = row["IWEL"][i*h[24]:(i+1)*h[24]]
            w = s["wells"][name]
            inj = w["injector"]
            if (iw[6] != (3 if inj else 1) or iw[10] != 1
                    or iw[22] != int(inj or allow_crossflow)
                    or iw[7] not in ((2, 7) if inj else (1, 7))):
                raise ValueError(f"unexpected well status or control at {name}, day {s['day']}")
            w["bhp_limited"] = iw[7] == 7
        yield s
