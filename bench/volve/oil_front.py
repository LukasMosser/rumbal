"""Local immobile oil component replay. Pressures and donors are prescribed.
See oil-entry.md for the fixed 20-step layout, assumptions and data credits.
"""
from argparse import ArgumentParser
from bisect import bisect_left
import csv
from pathlib import Path
from bench.volve.flow_compare import columns, restarts, CELLS

WINDOWS = {402568: [41, 51, 57], 445874: [0, 1], 456466: [11, 21, 31, 41]}


def ijk(g):
    return g % 108 + 1, g // 108 % 100 + 1, g // 10800 + 1


def interp(v, x, y):
    n = min(len(x) - 1, max(1, bisect_left(x, v)))
    return y[n - 1] + (v - x[n - 1]) * (y[n] - y[n - 1]) / (x[n] - x[n - 1])


def balance(donors, previous, dt, properties):
    """Test the oil-bearing solution with prescribed donor states and pressure drops."""
    old_oil, old_gas = previous
    ratios = [entry[-1] for entry in donors]
    if old_oil > 0:
        ratios.append(old_gas / old_oil)
    if not ratios:
        raise ValueError("No mobile donors or previous oil")
    rs = min(ratios)
    for _ in range(120):
        mass, gas = previous
        rho, storage = properties(rs)
        for dp, gravity, density, conductance, ratio in donors:
            volume = dt * conductance * max(dp - gravity * (rho + density), 0.)
            mass += volume
            gas += volume * ratio
        if mass == 0:
            return 0., 0., 1., None, 0., 0.
        if abs(gas / mass - rs) < 1.e-10:
            sw = 1. - mass / storage
            return mass, gas, sw, rs, storage * (1. - sw) - mass, storage * (1. - sw) * rs - gas
        rs = gas / mass
    raise ValueError("Composition iteration did not converge")


def audit(args):
    import numpy as np

    if not __debug__:
        raise ValueError("This benchmark needs the model consistency assertions enabled")
    text = (args.case / "VOLVE.DATA").read_text()
    def part(s, e):
        return text.split("\n" + s + "\n", 1)[1].split("\n" + e + "\n", 1)[0]

    def vals(s):
        return np.fromstring(text.split("\n" + s + "\n", 1)[1].split("/", 1)[0], sep=" ")

    def tables(s, e):
        return [np.fromstring(r, sep=" ") for r in part(s, e).split("/") if r.strip()]

    curves = [row.reshape(-1, 4).T for row in tables("SWOF", "SGOF")]
    density = tables("DENSITY", "PVTW")
    rock = tables("ROCK", "TOLCRIT" if "\nTOLCRIT\n" in text else "SWOF")
    swl = vals("SWL")
    pivot = 1 - vals("SOWCR")
    pvto = [[]]
    for row in part("PVTO", "PVDG").strip().split("/")[:-1]:
        if not row.strip():
            pvto.append([])
            continue
        data = np.fromstring(row, sep=" ")
        _, pressure, bo, mu = data[0], data[1::3], data[2::3], data[3::3]
        assert len(pressure) >= 2
        pvto[-1].append((data[0], pressure, 1 / bo, 1 / (bo * mu)))
    geo = columns(args.grid / "cells.csv", ["global", "depth", "edited_pv", "eqlnum", "fipnum"])
    order = geo["global"].astype(int)
    links = {g: {} for g in WINDOWS}
    with (args.grid / "connections.csv").open() as f:
        for row in csv.DictReader(f):
            a, b = int(row["a"]), int(row["b"])
            for x, y in ((a, b), (b, a)):
                if x in links:
                    assert y not in links[x]
                    links[x][y] = float(row["trans"])
    selected = set(WINDOWS).union(*links.values())
    ix = {g: np.searchsorted(order, g) for g in selected}
    assert all(order[i] == g for g, i in ix.items())
    assert all(geo["eqlnum"][i] == geo["fipnum"][i] for i in ix.values())
    assert all(geo["eqlnum"][ix[g]] == geo["eqlnum"][ix[h]] for g in links for h in links[g])
    for backend in ("cpu", "metal"):
        with (args.case / backend / "effective-completions.csv").open() as f:
            for row in csv.DictReader(f):
                assert tuple(int(row[k]) for k in "ijk") not in map(ijk, WINDOWS)

    def oil(g, s, replace_rs=None):
        i = ix[g]
        p, sw, sg, rs = (s[k][i] for k in ("pressure", "sw", "sg", "rs"))
        if replace_rs is not None:
            rs = replace_rs
        region = int(geo["eqlnum"][i]) - 1
        table = pvto[region]
        m = min(len(table) - 1, max(1, bisect_left([u[0] for u in table], rs)))
        br = table[m - 1:m + 1]
        bo, mo = [interp(rs, [x[0] for x in br], [interp(p, x[1], x[k]) for x in br]) for k in (2, 3)]
        sat, kw, ko, _ = curves[int(36 <= ijk(g)[2] <= 45)]
        lower, upper = sat[kw == 0][-1], sat[ko == 0][0]
        y = lower + (upper - lower) * max(sw - swl[g], 0.) / (pivot[g] - swl[g])
        kr = np.interp(min(y, upper), sat, ko)
        ro, _, rg = density[region]
        pref, cr = rock[region][:2]
        x = (p - pref) * cr
        storage = geo["edited_pv"][i] * (1 + x + .5 * x * x) * bo
        return bo * (ro + rs * rg), kr * mo, storage

    histories, inventories = {}, {}
    rows = []
    days = sorted({d for times in WINDOWS.values() for d in times})
    for r in restarts(args.flow, max(days)):
        day = r["DOUBHEAD"][0]
        if day not in days:
            continue
        data = {"Flow": {k: np.asarray(r[v], dtype=float) for k, v in CELLS.items()}}
        for backend in ("cpu", "metal"):
            path = f"{backend}-states/day-{day:g}.csv" if day else "initial.csv"
            data[backend] = columns(args.case / path, ["global", *CELLS])
            assert np.array_equal(data[backend]["global"], order)
        for g, times in WINDOWS.items():
            if day not in times:
                continue
            i = ix[g]
            for name, state in data.items():
                if day == times[0]:
                    assert state["sw"][i] == 1 and state["sg"][i] == 0
                    inventories[g, name] = 0.
                    continue
                dt = day - times[times.index(day) - 1]
                rho, mobility, storage = oil(g, state)
                assert mobility == 0 and -1.e-7 <= state["sg"][i] <= 0.
                donors = []
                for h, trans in links[g].items():
                    j = ix[h]
                    assert state["sg"][j] == 0
                    assert 0 < min(state["pressure"][i], state["pressure"][j])
                    assert max(state["pressure"][i], state["pressure"][j]) < 512
                    density_h, mob, _ = oil(h, state)
                    if mob > 0:
                        donors.append((state["pressure"][j] - state["pressure"][i],
                                       (geo["depth"][j] - geo["depth"][i]) * .5 * 9.80665e-5,
                                       density_h, trans * mob, state["rs"][j]))
                # Evaluate the exported inventory independently of the local replay.
                measured = storage * (1 - state["sw"][i] - state["sg"][i])
                net = sum(c * max(dp - head * (rho + rh), 0.) for dp, head, rh, c, _ in donors)
                residual = measured - inventories[g, name] - dt * net
                inventories[g, name] = measured
                bound = dt * 2.**-15 * sum(v[3] for v in donors)

                def properties(ratio):
                    density_i, _, capacity = oil(g, state, ratio)
                    return density_i, capacity

                for sign in ((-1, 0, 1) if name == "Flow" else (0,)):
                    key = g, name, sign
                    shift = sign * 2.**-15
                    faces = [(dp + shift, *other) for dp, *other in donors]
                    prior = histories.get(key, (0., 0.))
                    m, n, sw, x, oil_err, gas_err = balance(faces, prior, dt, properties)
                    table = pvto[int(geo["eqlnum"][i]) - 1]
                    saturated = interp(state["pressure"][i], [t[1][0] for t in table], [t[0] for t in table])
                    assert pivot[g] <= sw <= 1. and x is not None and 0. <= x < saturated
                    histories[key] = m, n
                    rows.append(dict(day=day, i=ijk(g)[0], j=ijk(g)[1], k=ijk(g)[2], solver=name,
                                     drop_shift_bar=shift, exported_sw=state["sw"][i], sw=sw,
                                     exported_rs=state["rs"][i], rs=x, oil_sm3=m, gas_sm3=n,
                                     oil_error=oil_err, gas_error=gas_err, exported_oil_residual=residual,
                                     pressure_round_oil_sm3=bound if name == "Flow" else ""))
    assert len(rows) == 5 * sum(len(times) - 1 for times in WINDOWS.values())
    return rows


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--grid", type=Path, required=True)
    cli.add_argument("--case", type=Path, required=True)
    cli.add_argument("--flow", type=Path, required=True, help="Flow .UNRST file")
    cli.add_argument("--output", type=Path, required=True)
    args = cli.parse_args()
    rows = audit(args)
    with args.output.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
