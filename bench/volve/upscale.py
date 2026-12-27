"""Recover well-connected storage and pairwise conductances from the static Volve graph."""
import argparse
import csv
from collections import defaultdict
from datetime import date
from hashlib import sha256
from io import BufferedReader, BytesIO
from math import fsum
from pathlib import Path
from xml.sax.saxutils import escape
from zipfile import ZipFile

from . import study
from . import darcy, field, regions
from .atlas import read, table
from .__main__ import save_csv, save_json
from .workbook import verified_bytes

# One unit in the static METRIC CSV is m³ cP / (bar day).
METRIC_TO_SI = 1e-3 / (regions.BAR * field.DAY)
NAMES = tuple(regions.GROUPS)
PAIRS = [(edge["from"], edge["to"]) for edge in regions.connect({}, 1., 1., 1.)["connections"]]
LABELS = {"F12": "F-12", "F14": "F-14", "NW": "NW", "Water": "Water"}
ISOLATED = "isolated-"


def indices(ids, values):
    """Map global logical addresses to compact indices, requiring an exact match."""
    import numpy as np

    positions = np.searchsorted(ids, values)
    if (positions >= len(ids)).any() or (ids[positions] != values).any():
        raise ValueError("Missing active cell")
    return positions


def network(ids, pv, a, b, trans):
    """Build the symmetric adjacency. Each input face is listed only once."""
    import numpy as np
    import scipy.sparse as sp

    if (not len(ids) or (np.diff(ids) <= 0).any() or (ids < 0).any()
            or not np.equal(np.floor(ids), ids).all() or len(ids) != len(pv)
            or not np.isfinite(pv).all() or (pv <= 0).any()):
        raise ValueError("Require unique sorted cells with positive pore volume")
    if (not np.isfinite(trans).all() or (trans <= 0).any() or (a == b).any()):
        raise ValueError("Nonpositive, nonfinite or self connection")
    src, dst = indices(ids, a), indices(ids, b)
    faces = sp.csr_matrix((trans, (src, dst)), shape=(len(ids), len(ids)))
    return faces + faces.T, src, dst


def solve_unit(adj, pv, left):
    """Apply a unit source and sink distributed by edited PV in one connected pair."""
    import numpy as np
    from scipy.sparse.csgraph import laplacian
    from scipy.sparse.linalg import splu

    rhs = pv / np.where(left, pv[left].sum(), -pv[~left].sum())
    matrix = laplacian(adj).tocsc()
    keep = np.arange(len(pv)) != np.argmax(matrix.diagonal())
    factor = splu(matrix[keep][:, keep].tocsc(), permc_spec="MMD_AT_PLUS_A",
                   diag_pivot_thresh=0., options={"SymmetricMode": True})
    p = np.zeros_like(rhs)
    p[keep] = factor.solve(rhs[keep])

    # Reassemble conservative fluxes to avoid cancellation in the diagonal
    # terms. Refine once and check even the row removed to fix the datum.
    faces = adj.tocoo()
    u, v, t = faces.row, faces.col, faces.data

    def residual():
        return rhs - np.bincount(u, weights=t*(p[u]-p[v]), minlength=len(p))

    p[keep] += factor.solve(residual()[keep])
    error = abs(residual())
    drop = float(rhs @ p)
    cut = left[u] & ~left[v]
    flux = float(t[cut] @ (p[u[cut]]-p[v[cut]]))
    power = float(.5 * t @ (p[u]-p[v])**2)
    upper = float(t[cut].sum())
    if (not np.isfinite([power, flux, drop]).all() or drop <= 0 or 1/drop > upper*(1+1e-8)
            or max(abs(flux-1), abs(power/drop-1), error.sum()) > 1e-8):
        raise ValueError("Failed unit-flow, energy or conductance bound check")
    return dict(cells=len(p), left_pv=float(pv[left].sum()), right_pv=float(pv[~left].sum()),
                source_drop_bar=drop, effective_metric=1/drop, unit_flux=flux,
                max_cell_residual=float(error.max()), total_abs_residual=float(error.sum()),
                relative_power_error=abs(power/drop-1))


def pair_tests(adj, pv, labels, active, left, right):
    """Seal the other groups and add the conducting components in parallel."""
    import numpy as np
    from scipy.sparse.csgraph import connected_components

    section = np.flatnonzero(active & ((labels == left) | (labels == right)))
    graph = adj[section][:, section]
    _, component = connected_components(graph, directed=False)
    source = labels[section] == left
    both = np.intersect1d(component[source], component[~source])
    result = []
    for c in both:
        subset = np.flatnonzero(component == c)
        result.append(solve_unit(graph[subset][:, subset], pv[section[subset]], source[subset]))
    return result


def conductances(grid, baseline):
    import numpy as np
    import scipy
    from scipy.sparse.csgraph import connected_components

    meta = read(grid, "summary.json")
    nx, ny, nz = meta["dims"]
    def columns_from(filename, *names):
        with (grid/filename).open(encoding="utf8") as source:
            header = next(csv.reader(source))
            return np.loadtxt(source, delimiter=",", usecols=tuple(header.index(k) for k in names),
                              unpack=True)

    ids, fip, pv = columns_from("cells.csv", "global", "fipnum", "edited_pv")
    a, b, t = columns_from("connections.csv", "a", "b", "trans")
    if (len(t) != meta["connections"] or len(ids) != meta["active_cells"]
            or ids[-1] >= nx*ny*nz or abs(pv.sum()-meta["edited_pv_rm3"]) > .01):
        raise ValueError("Grid summary and exported graph disagree")
    adj, u, v = network(ids, pv, a, b, t)
    region_map = {i: k for k, name in enumerate(NAMES) for i in regions.GROUPS[name]}
    groups = np.array([region_map[x] for x in fip])
    ncc, components = connected_components(adj, directed=False)
    wells = table(baseline/"completions.csv")
    perforations = np.unique([(int(r["i"])-1) + nx*((int(r["j"])-1) + ny*(int(r["k"])-1))
                              for r in wells])
    well_components = np.unique(components[indices(ids, perforations)])
    if len(well_components) != 1:
        raise ValueError("Completion cells span separate domains. Revise the tank partition.")
    active = components == well_components[0]
    fractions = {name: float(pv[active & (groups == i)].sum()/pv[groups == i].sum())
                 for i, name in enumerate(NAMES)}
    audit = []
    contacts = []
    islands = []
    for left, right in PAIRS:
        i, j = NAMES.index(left), NAMES.index(right)
        faces = (((groups[u] == i) & (groups[v] == j)) | ((groups[u] == j) & (groups[v] == i)))
        main_faces = faces & active[u]
        omitted = faces & ~active[u]
        for c in np.unique(components[u[omitted]]):
            selected = omitted & (components[u] == c)
            points = np.unique(np.concatenate((a[selected], b[selected])).astype(int) % (nx*ny))
            islands.append(dict(left=left, right=right, cells=int((components == c).sum()),
                                faces=int(selected.sum()), columns=[[int(z%nx+1), int(z//nx+1)]
                                                                    for z in points]))
        solved = pair_tests(adj, pv, groups, active, i, j)
        coefficient = fsum(x["effective_metric"] for x in solved)
        if bool(main_faces.any()) != bool(coefficient):
            raise ValueError("Conducting pair count mismatch")
        audit.append(dict(left=left, right=right, grid_faces=int(faces.sum()),
                          connected_faces=int(main_faces.sum()), all_face_sum=float(t[faces].sum()),
                          connected_face_sum=float(t[main_faces].sum()), effective_metric=coefficient,
                          tests=solved))
        if coefficient > 0:
            contacts.append({"from": left, "to": right, "transmissibility_m3": coefficient*METRIC_TO_SI})
    planar = ids.astype(int) % (nx*ny)
    whole = np.bincount(planar, weights=pv, minlength=nx*ny)
    reachable = np.bincount(planar, weights=pv*active, minlength=nx*ny)
    columns = [dict(i=int(k%nx+1), j=int(k//nx+1), total_pv=float(whole[k]),
                    connected_pv=float(reachable[k])) for k in np.flatnonzero(whole)]
    info = dict(cells=len(ids), links=len(t), components=int(ncc), completions=len(perforations),
                connected_cells=int(active.sum()), connected_pv=float(pv[active].sum()),
                total_pv=float(pv.sum()), connected_fraction=fractions, pairs=audit, islands=islands,
                native_pinch=meta.get("native_pinch", False),
                input_sha256={f: sha256((grid/f).read_bytes()).hexdigest()
                              for f in ("cells.csv", "connections.csv", "summary.json")},
                numpy=np.__version__, scipy=scipy.__version__)
    return contacts, info, columns


def split_storage(case, fractions):
    """Preserve U(t=0) exactly. Give the disconnected share zero well and face flux."""
    engaged, dormant = [], []
    for tank in case["tanks"]:
        frac = fractions[tank["id"]]
        if not 0 < frac <= 1:
            raise ValueError("Invalid connected fraction")
        pv = tank["rock"]["pore_volume_m3"]
        engaged.append(dict(tank, rock=dict(tank["rock"], pore_volume_m3=pv*frac)))
        if frac < 1:
            dormant.append(dict(tank, id=ISOLATED+tank["id"],
                                rock=dict(tank["rock"], pore_volume_m3=pv*(1-frac))))
    return dict(case, tanks=engaged+dormant)


def variants(case, contacts, fractions):
    """Separate topology, transmissibility and storage changes without recalibration."""
    selected = {(e["from"], e["to"]) for e in contacts}
    prior = [e for e in case["connections"] if (e["from"], e["to"]) in selected]
    if len(prior) != len(contacts):
        raise ValueError("Old and new pair orientations differ")
    model = dict(case, connections=contacts)
    return dict(previous=case, topology=dict(case, connections=prior), conductance=model,
                partitioned=split_storage(model, fractions))


def aggregate(tanks, offsets):
    """Roll any dormant shares back up for the regional and field comparisons."""
    by_id = defaultdict(list)
    for tank in tanks:
        by_id[tank["id"].removeprefix(ISOLATED)].append(tank)
    if set(by_id) != set(offsets):
        raise ValueError("Missing or unexpected compartment")
    cells = {}
    for name, ts in by_id.items():
        pv = [t["pore_volume_m3"] for t in ts]
        hc = [v*(1-t["sw"]) for v, t in zip(pv, ts)]
        weight = pv if name == "Water" else hc
        pressure = fsum(t["pressure_pa"]*w for t, w in zip(ts, weight))/fsum(weight)
        cells[name] = dict(pressure=pressure/regions.BAR - regions.DATUM + offsets[name],
                           sw=fsum(t["sw"]*w for t, w in zip(ts, pv))/fsum(pv),
                           sg=fsum(t["sg"]*w for t, w in zip(ts, pv))/fsum(pv),
                           hc=fsum(hc), export=-fsum(t["net_inflow_sm3"]["water"] for t in ts))
    # The reported water-region pressure uses PV. For the field mean, however,
    # even its invaded part must be weighted by HC volume before aggregation.
    weighted = fsum(t["pore_volume_m3"]*(1-t["sw"]) *
                    (t["pressure_pa"]/regions.BAR - regions.DATUM + offsets[name])
                    for name, ts in by_id.items() for t in ts)
    avg = weighted/fsum(c["hc"] for c in cells.values())
    return avg, cells


def replay(case, dates, references, binary):
    report = study.rumbal.run(case, binary=binary)
    offsets = {name: float(references[dates[0]["date"], name]["reference"]) for name in NAMES}
    start = date.fromisoformat(dates[0]["date"])
    series = []
    for state, obs in zip(report["states"], dates, strict=True):
        stamp = obs["date"]
        if state["time_s"] != (date.fromisoformat(stamp)-start).days*field.DAY:
            raise ValueError("Report endpoints do not line up")
        p, cells = aggregate(state["tanks"], offsets)
        for name, cell in cells.items():
            ref = references[stamp, name]
            cell.update(reference=float(ref["reference"]), sw_reference=float(ref["sw_reference"]),
                        sg_reference=float(ref["sg_reference"]),
                        export_reference=float(ref["water_export_reference"]))
        series.append(dict(date=stamp, pressure=p, reference=float(obs["eclipse"]), cells=cells))
    return report, series


def score(series):
    result = regions.metrics(series)
    for name in NAMES:
        values = [s["cells"][name] for s in series]
        result[name]["export_mae_sm3"] = fsum(abs(c["export"]-c["export_reference"])
                                              for c in values) / len(series)
    return result


def sensitivity(out, other):
    """Compute paired differences only when the dynamic controls are identical."""
    for name in ("matched", "raw", "adjusted"):
        m, ref = (read(d/name, "rumbal.json") for d in (out, other))
        if m["schedule"] != ref["schedule"] or m["pvt"] != ref["pvt"] or m["relperm"] != ref["relperm"]:
            raise ValueError("The two grid studies use different controls or properties")
    fresh, previous = (read(d, "summary.json")["grid"] for d in (out, other))
    shifts = []
    for new, old in zip(fresh["pairs"], previous["pairs"], strict=True):
        if (new["left"], new["right"]) != (old["left"], old["right"]):
            raise ValueError("Connection order changed")
        shifts.append(dict(left=new["left"], right=new["right"],
                           current_metric=new["effective_metric"], previous_metric=old["effective_metric"]))
    worst = {}
    for new, old in zip(table(out/"field.csv"), table(other/"field.csv"), strict=True):
        if any(new[k] != old[k] for k in ("control", "variant", "date")):
            raise ValueError("Sensitivity histories are misaligned")
        if new["variant"] != "partitioned":
            continue
        entry = worst.setdefault(new["control"], {})
        for key in ("pressure_bar", "f12_export_sm3"):
            delta = float(new[key])-float(old[key])
            if key not in entry or abs(delta) > abs(entry[key]["signed"]):
                entry[key] = dict(signed=delta, date=new["date"])
    save_json(out/"sensitivity.json", dict(previous_sha256=previous["input_sha256"],
                                          current_sha256=fresh["input_sha256"], shifts=shifts, worst=worst))


def island_history(lines, dates):
    """Check both directions of the published 8–9 totals at each reference endpoint."""
    result = []
    step = -1
    region = None
    for line in lines:
        if line.startswith(b"  BALANCE  AT"):
            step += 1
            _, ordinal, day, month, year = next(lines).split()[:5]
            stamp = date(int(year), regions.ref.MONTHS.index(month)+1, int(day)).isoformat()
            if step >= len(dates) or int(ordinal) != step or stamp != dates[step]["date"]:
                raise ValueError("Misaligned island history")
            region = None
        elif line.strip().startswith(b": FIPNUM  REPORT REGION"):
            region = int(line.split()[4])
        elif line.startswith(b" :OUTFLOW TO REGION") and region in (8, 9):
            if int(line.split()[3]) != 17-region:
                continue
            values = regions.ref._totals(line, b"OUTFLOW TO REGION")
            if region == 8:
                if step != len(result)+1:
                    raise ValueError("Missing 8 to 9 export")
                result.append(dict(date=stamp, **dict(zip(regions.COMP, values, strict=True))))
            elif not result or result[-1].get("reverse_checked") or result[-1]["date"] != stamp or any(
                    result[-1][k] != -v for k, v in zip(regions.COMP, values, strict=True)):
                raise ValueError("Inconsistent opposing exports")
            else:
                result[-1]["reverse_checked"] = True
    if len(result) != len(dates)-1 or not all(r.get("reverse_checked") for r in result):
        raise ValueError("Incomplete island history")
    return result


def run_study(grid, baseline, out, binary, other=None):
    contacts, info, columns = conductances(grid, baseline)
    out.mkdir(parents=True, exist_ok=True)
    save_json(out/"connections.json", contacts)
    save_json(out/"connected_fraction.json", info["connected_fraction"])
    save_csv(out/"columns.csv", columns)
    dates = table(baseline/"field-history.csv")
    refs = {(s["date"], s["tank"]): s for s in table(baseline/"matched"/"regions.csv")}
    fields, regional, scores = [], [], {}
    for control in ("matched", "adjusted", "raw"):
        case = read(baseline/control, "rumbal.json")
        scores[control] = {}
        for name, model in variants(case, contacts, info["connected_fraction"]).items():
            report, series = replay(model, dates, refs, binary)
            if name == "previous" and any(abs(s["pressure"]-float(d[control])) > 1e-7
                                          for s, d in zip(series, dates, strict=True)):
                raise ValueError("Previous case did not reproduce its saved pressure")
            summary = {k: score(rows) for k, rows in study.periods(series).items()}
            if name == "partitioned":
                directory = out/control
                directory.mkdir(exist_ok=True)
                save_json(directory/"rumbal.json", model)
                audit = darcy.compare(model, report, directory, dates=[d["date"] for d in dates])
                if not audit["passed"]:
                    raise ValueError(f"Reduced Darcy comparison failed in {control}")
                summary["darcy"] = audit
            scores[control][name] = summary
            print(control, name, round(summary["all"]["field"]["mae_bar"], 4), "bar MAE", flush=True)
            for s in series:
                stamps = dict(control=control, variant=name, date=s["date"])
                fields.append(dict(**stamps, pressure_bar=s["pressure"], reference_bar=s["reference"],
                                   f12_export_sm3=s["cells"]["F12"]["export"],
                                   f12_reference_sm3=s["cells"]["F12"]["export_reference"]))
                regional.extend(dict(**stamps, tank=k, **v) for k, v in s["cells"].items())
    save_json(out/"summary.json", dict(grid=info, scores=scores))
    save_csv(out/"field.csv", fields)
    save_csv(out/"regions.csv", regional)
    if other is not None:
        sensitivity(out, other)
    render(out, baseline)
    (out/"upscale.md").write_bytes(Path(__file__).with_suffix(".md").read_bytes())
    return info, scores


INK, SEA, ORANGE, FAINT = "#14353f", "#007c71", "#b45324", "#49626b"


def label(x, y, value, size=16, color=INK, anchor="start", bold=False):
    return (f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}" '
            f'font-weight="{600 if bold else 400}">{escape(str(value))}</text>')


def line(x, y, x2, y2, color="#c4d3d4", width=1):
    return f'<path d="M{x} {y}L{x2} {y2}" stroke="{color}" stroke-width="{width}"/>'


def figure(path, title, subtitle, pieces):
    body = "".join(pieces)
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="650" viewBox="0 0 1200 650">
    <title>{escape(title)}</title>
    <rect width="1200" height="650" fill="#fffef9"/>
    <g font-family="Arial, sans-serif">
    {label(50, 36, 'R U M B A L     /     V O L V E     •     2 0 0 8 – 2 0 1 6', 13, SEA, bold=True)}
    <text x="49" y="84" font-family="Georgia, serif" font-size="40" fill="{INK}">{escape(title)}</text>
    {label(50, 115, subtitle, 18, FAINT)}
    {body}
    {line(50, 601, 1150, 601)}
    {label(50, 628, 'Equinor and Volve partners    •    Grid adapted from dabiged / Volve2OPM (CC BY-NC-SA 4.0)    •    See upscale.md for sources and assumptions.', 14, FAINT)}
    </g></svg>"""
    path.write_text(svg, encoding="utf8")


def map_figure(out, baseline, info):
    def x(i):
        return 73 + (int(i)-14)*6.8

    def y(j):
        return 162 + (int(j)-19)*6.8

    blocks = defaultdict(list)
    for col in table(out/"columns.csv"):
        share = float(col["connected_pv"])/float(col["total_pv"])
        fill = "#cbd1d3" if share == 0 else ("#5cb4a1" if share == 1 else "#dfb254")
        blocks[fill].append(f'M{x(col["i"])-3.5:.1f} {y(col["j"])-3.5:.1f}h7v7h-7z')
    pieces = [f'<path d="{"".join(paths)}" fill="{fill}"/>' for fill, paths in blocks.items()]
    for tick in range(20, 101, 10):
        pieces.append(label(x(tick), 149, tick, 13, FAINT, "middle"))
    for tick in range(20, 76, 10):
        pieces.append(label(58, y(tick)+4, tick, 13, FAINT, "end"))
    for i, (color, title) in enumerate([("#5cb4a1", "All layers connected"), ("#dfb254", "Mixed column"),
                                        ("#cbd1d3", "No connected cells")]):
        X = [50, 302, 495][i]
        pieces += [f'<rect x="{X}" y="573" width="14" height="14" fill="{color}"/>',
                   label(X+21, 586, title, 15)]
    wells = read(baseline, "grid-logical.json")["wells"]
    for well in wells.values():
        if well["workbook"]:
            d = " ".join(f"{x(i):.1f},{y(j):.1f}" for i, j in well["path"])
            for width, color in [(5, "#fffef9"), (2.5, INK)]:
                pieces.append(f'<polyline points="{d}" fill="none" stroke="{color}" '
                              f'stroke-linejoin="round" stroke-linecap="round" stroke-width="{width}"/>')
    for island in info["islands"]:
        points = island["columns"]
        cx = fsum(x(i) for i, _ in points)/len(points)
        cy = fsum(y(j) for _, j in points)/len(points)
        pieces.append(f'<circle cx="{cx}" cy="{cy}" r="16" stroke="{ORANGE}" stroke-width="3" fill="none"/>')
    sub = (f'{info["connected_cells"]:,} of {info["cells"]:,} cells share a path through positive '
           f'transmissibilities to the {info["completions"]:,} completion cells.')
    pieces += [label(705, 162, "Connected pore volume by region", 22, bold=True)]
    for i, (name, v) in enumerate(info["connected_fraction"].items()):
        z = 207 + i*43
        pieces += [label(705, z+5, LABELS[name], 16),
                   line(776, z, 1048, z, "#e0e6e5", 17), line(776, z, 776+272*v, z, SEA, 17),
                   label(1149, z+5, f"{100*v:.2f}%", 16, anchor="end")]
    pieces += [label(705, 397, "Contacts outside the well domain", 22, bold=True)]
    if info["islands"]:
        for i, s in enumerate(info["islands"]):
            name = LABELS[s["left"]] + " to " + LABELS[s["right"]]
            pieces.append(label(705, 430+25*i, f'{name} · {s["faces"]} faces on a {s["cells"]:,}-cell island', 17, ORANGE))
    else:
        pieces.append(label(705, 430, "No direct contact is isolated.", 17, FAINT))
    pieces += [label(705, 465, "The static graph tests whether flow is possible.", 16, FAINT),
               label(705, 488, "It does not establish the direction or rate of flow.", 16, FAINT),
               label(705, 541, "Map coordinates are grid indices I and J.", 16, FAINT),
               label(705, 564, "Black traces show the workbook wells.", 16, FAINT)]
    figure(out/"connectivity.svg", "Which cells can exchange fluid with the wells?", sub, pieces)


def pressure_figure(out, scores):
    rows = [r for r in table(out/"field.csv") if r["control"] == "matched"]
    series = {k: [r for r in rows if r["variant"] == k] for k in ("previous", "partitioned")}
    days = [date.fromisoformat(s["date"]) for s in series["previous"]]
    snapshot = date(2010, 8, 8)
    idx = days.index(snapshot)
    names = ["ECLIPSE archive", "Previous fit", "Grid conductance and connected storage"]
    colors = [INK, ORANGE, SEA]
    pieces = []
    for name, color, x in zip(names, colors, (52, 258, 439)):
        pieces += [line(x, 151, x+27, 151, color, 3), label(x+36, 156, name, 16)]
    for j, (title, key, ref, scale, ticks) in enumerate([
            ("Field pressure · bar absolute", "pressure_bar", "reference_bar", 1, range(280, 401, 20)),
            ("F-12 cumulative water export · million Sm³", "f12_export_sm3",
             "f12_reference_sm3", 1e-6, [-.5, 0, .5, 1, 1.5, 2, 2.5, 3])]):
        x0, ww = 94+j*584, 470
        pieces.append(label(x0-42, 204, title, 20, bold=True))

        def px(d, origin=x0, width=ww):
            return origin + width*(d-days[0]).days/(days[-1]-days[0]).days

        def py(v, scale_ticks=ticks):
            return 459 - 230*(v-scale_ticks[0])/(scale_ticks[-1]-scale_ticks[0])

        for v in ticks:
            pieces += [line(x0, py(v), x0+ww, py(v), "#8ca4a3" if v == 0 else "#d6e2df"),
                       label(x0-9, py(v)+5, v, 14, FAINT, "end")]
        for year in range(2008, 2017):
            pieces.append(label(px(date(year, 1, 1)), 483, year, 14, FAINT, "middle"))
        if j:
            pieces.append(line(px(snapshot), 229, px(snapshot), 459, "#8ca4a3", 1.5))
        data = [(series["previous"], ref), (series["previous"], key), (series["partitioned"], key)]
        for color, (ts, column) in reversed(list(zip(colors, data))):
            vals = [float(s[column])*scale for s in ts]
            coords = " ".join(f"{px(d):.1f},{py(v):.1f}" for d, v in zip(days, vals, strict=True))
            pieces.append(f'<polyline points="{coords}" fill="none" stroke="{color}" '
                          'stroke-linejoin="round" stroke-width="2"/>')
            if j:
                pieces.append(f'<circle cx="{px(snapshot)}" cy="{py(vals[idx])}" r="4.5" '
                              f'fill="{color}" stroke="white" stroke-width="1"/>')
    pieces += [label(50, 533, "Mean absolute pressure error", 19, bold=True),
               label(636, 533, "F-12 net export by 8 August 2010", 19, bold=True)]
    for i, name in enumerate(series):
        mae = scores["matched"][name]["all"]["field"]["mae_bar"]
        pieces.append(label(50+205*i, 568, f'{names[i+1] if i == 0 else "Grid model"}   {mae:.2f} bar',
                            17, colors[i+1], bold=True))
    for i, (ts, column) in enumerate(data):
        pieces.append(label(636+i*175, 568, f'{float(ts[idx][column]):+,.0f} Sm³', 17, colors[i], bold=True))
    figure(out/"pressure.svg", "Pressure and water transfer across compartments",
           "Both models take the same regional net withdrawals at 339 report intervals. Positive export denotes water leaving F-12.", pieces)


def render(out, baseline):
    summary = read(out, "summary.json")
    map_figure(out, baseline, summary["grid"])
    pressure_figure(out, summary["scores"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Path, default=Path("target/volve/fullgrid"))
    parser.add_argument("--study", type=Path, default=Path("output/volve-connected"))
    parser.add_argument("--output", type=Path, default=Path("output/volve-upscale"))
    parser.add_argument("--binary", type=Path, default=Path("target/release/rumbal"))
    parser.add_argument("--other", type=Path, help="Earlier upscaling output for grid sensitivity")
    parser.add_argument("--archive", type=Path, help="Check archived FIPNUM 8 to 9 export at each report")
    args = parser.parse_args()
    run_study(args.grid, args.study, args.output, args.binary, args.other)
    if args.archive:
        raw = verified_bytes(args.archive, regions.ref.URL, regions.ref.SHA256, 25_000_000)
        with ZipFile(BytesIO(raw)) as z, BufferedReader(z.open("VOLVE_2016.PRT")) as lines:
            save_csv(args.output/"island.csv", island_history(lines, table(args.study/"field-history.csv")))
