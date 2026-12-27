"""Reconstruct Volve's static corner-point grid and verify a local Darcy export."""

import argparse
from array import array
from collections import Counter, defaultdict
import csv
from io import BufferedReader, BytesIO
from itertools import islice
import json
from math import fsum, isfinite
from pathlib import Path
import subprocess
from zipfile import ZipFile

from . import completions, reference
from .completions import NX, NY, NZ, _index
from .workbook import verified_bytes

URL = ("https://raw.githubusercontent.com/dabiged/Volve2OPM/"
       "8c724cfca4ec44c0a95ed880d7473eefae0a531a/Includes/"
       "GRID_postF1B_Nov2013_locupd_12112013.grdecl")
SHA256 = "a91cd9211ced95aedd1c490ca3cdd1434ac1de962ceef4f19cd47f2b20a2e401"
PLANE = NX * NY
SIZE = PLANE * NZ


def _records(lines):
    """Read echoed records in the pinned GRID and EDIT sections only."""
    for line in lines:
        if line.rstrip() == b" 1: ACTNUM":
            yield "ACTNUM"
            break
    for line in lines:
        if not line.startswith((b" 0:", b" 1:")):
            continue
        data = line[3:].split(b"--")[0].strip()
        if data == b"PROPS":
            return
        if data and data not in (b"INCLUDE", b"INIT", b"EDIT"):
            data, slash, _ = data.partition(b"/")
            yield (data + slash).decode("ascii").replace("'", "")
    raise ValueError("Incomplete Volve GRID")


def _box(box):
    i1, i2, j1, j2, k1, k2 = map(int, box)
    _index(i1, j1, k1)
    _index(i2, j2, k2)
    if i1 > i2 or j1 > j2 or k1 > k2:
        raise ValueError("Reversed edit range")
    for k in range(k1, k2+1):
        for j in range(j1, j2+1):
            start = _index(i1, j, k)
            yield from range(start, start+i2-i1+1)


def _offset(row):
    dz, i1, i2, j1, j2, k1, k2, *end = float(row[0]), *map(int, row[1:])
    if (not i1) == (not i2) or (not j1) == (not j2) or end != [i1, i2, j1, j2] or (k1, k2) != (1, NZ):
        raise ValueError("Expected one ADDZCORN corner for all layers")
    _index(i1+i2, j1+j2, 1)
    return (2*(j1+j2-1) + bool(j2))*2*NX + 2*(i1+i2-1) + bool(i2), dz


def _properties(lines):
    fields = {"MULTZ": array("d", [1.])*SIZE, "PORV": array("d", [1.])*SIZE}
    shifts, sides = Counter(), {}
    faults, factors = [], []
    regions = {}
    records = _records(lines)
    for key in records:
        if key in ("ACTNUM", "PORO", "PERMX", "PERMZ", "FLUXNUM"):
            values = array("d")
            for line in records:
                values.extend(map(float, line.rstrip("/").split()))
                if line.endswith("/"):
                    break
            if len(values) != SIZE:
                raise ValueError(f"Wrong number of entries in {key}")
            fields[key] = values
            continue
        if key in ("PINCH", "MINPV", "RPTGRID"):
            value = next(records).split()
            if key == "PINCH" and value != ["0.3", "NOGAP", "/"]:
                raise ValueError("Unexpected PINCH")
            if key == "MINPV" and value != ["50", "/"]:
                raise ValueError("Unexpected MINPV")
            continue
        for line in records:
            if line == "/":
                break
            row = line.rstrip("/").split()
            if key == "COPY":
                src, dst = row
                fields[dst] = fields[src][:]
            elif key == "ADDZCORN":
                index, dz = _offset(row)
                shifts[index] += dz
            elif key in ("MULTFLT", "FAULTS"):
                (factors if key == "MULTFLT" else faults).append(line)
            elif key == "MULTIREG":
                prop, factor, region, kind = row
                if (prop, kind) != ("PORV", "F"):
                    raise ValueError("Unexpected MULTIREG")
                regions[int(region)] = float(factor)
            elif key in ("EQUALS", "MULTIPLY", "MAXVALUE"):
                prop, value, *box = row
                value = float(value)
                if prop == "TRANZ":
                    if key != "MAXVALUE" or value != 2000 or list(map(int, box)) != [1, NX, 1, NY, 1, NZ]:
                        raise ValueError("Unexpected TRANZ cap")
                    continue
                for g in _box(box):
                    if prop in ("MULTX", "MULTY"):
                        sides[prop[-1], g] = value
                    elif key == "EQUALS":
                        fields[prop][g] = value
                    elif key == "MULTIPLY":
                        fields[prop][g] *= value
                    else:
                        fields[prop][g] = min(value, fields[prop][g])
            else:
                raise ValueError(f"Unexpected Volve keyword {key}")
    for g, region in enumerate(fields["FLUXNUM"]):
        fields["PORV"][g] *= regions.get(region, 1.)
    # MULTX/Y are assignments, including overlaps. Emit each face exactly once.
    for n, ((side, g), value) in enumerate(sides.items()):
        i, j, k = g % NX + 1, g // NX % NY + 1, g // PLANE + 1
        faults.append(f"V{n} {i} {i} {j} {j} {k} {k} {side} /")
        factors.append(f"V{n} {value} /")
    return fields, shifts, faults, factors


def _geometry(raw, shifts):
    header, rest = raw.split(b"\nZCORN\n")
    coords, rest = rest.split(b"\nACTNUM\n")
    _, faults = rest.split(b"\nFAULTS\n", 1)
    # The pinned export uses six values per line. Reshape to one plane at a time.
    rows = (line for line in BytesIO(coords.rstrip().rstrip(b"/")) if line.strip())
    step = 4*PLANE//6
    yield header + b"\nZCORN\n"
    for _ in range(2*NZ):
        z = b" ".join(islice(rows, step)).split()
        if len(z) != 4*PLANE:
            raise ValueError("Incomplete ZCORN plane")
        for p, dz in shifts.items():
            z[p] = b"%.3f" % (float(z[p]) + dz)
        yield b" ".join(z) + b"\n"
    yield b"/\nFAULTS\n" + faults + b"\n"


def _field(out, key, values):
    out.write((key+"\n").encode())
    for p in range(0, SIZE, PLANE):
        out.write((" ".join(map(str, values[p:p+PLANE]))+"\n").encode())
    out.write(b"/\n")


def _deck(path, raw, fields, shifts, faults, factors):
    with path.open("wb") as out:
        out.write(b"RUNSPEC\nMETRIC\nDIMENS\n108 100 63 /\nGRID\n")
        out.writelines(_geometry(raw, shifts))
        out.write(("FAULTS\n"+"\n".join(faults)+"\n/\nMULTFLT\n"+"\n".join(factors)+"\n/\n").encode())
        for key in ("PORO", "PERMX", "PERMY", "PERMZ", "MULTZ", "FLUXNUM"):
            _field(out, key, fields[key])
        _field(out, "FIPNUM", fields["FIPNUM"])
        _field(out, "EQLNUM", fields["FIPNUM"])
        start = out.tell()
        _field(out, "ACTNUM", bytearray(map(int, fields["ACTNUM"])))
        out.write(b"END\n")
    return start


def _run(binary, deck, cells, edges=None):
    cmd = [binary, deck, "--grid-only", "--cells", cells]
    if edges:
        cmd += ["--connections", edges]
    return json.loads(subprocess.check_output(cmd))


def _mask(cells, multipliers):
    active = bytearray(SIZE)
    with cells.open() as stream:
        for row in csv.DictReader(stream):
            g = int(row["global"])
            active[g] = float(row["pv"])*multipliers[g] >= 50.
    return active


def _columns(out, regions, factors, active):
    columns, depths = defaultdict(list), {}
    pore_volume = Counter()
    with (out/"darcy-cells.csv").open() as stream, (out/"cells.csv").open("w", newline="") as dst:
        writer = csv.writer(dst)
        reader = csv.DictReader(stream)
        writer.writerow([*reader.fieldnames, "fipnum", "edited_pv"])
        for row in reader:
            g = int(row["global"])
            if g in depths or not active[g] or not regions[g]:
                raise ValueError("Unexpected Darcy cell")
            depths[g] = float(row["depth"])
            columns[g % PLANE].append((g, float(row["x"]), float(row["y"]), depths[g]))
            edited = float(row["pv"])*factors[g]
            if not isfinite(edited) or edited < 50 or int(row["eqlnum"]) != regions[g]:
                raise ValueError("Invalid Darcy cell volume or region")
            writer.writerow([*row.values(), regions[g], edited])
            pore_volume[regions[g]] += edited
    if len(depths) != sum(active):
        raise ValueError("Incomplete Darcy export")
    with (out/"columns.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow("i j x y depth min_depth max_depth count fipnum".split())
        for idx, cells in sorted(columns.items()):
            _, x, y, top = min(cells)
            zs = [c[-1] for c in cells]
            mode = Counter(regions[c[0]] for c in cells).most_common(1)[0][0]
            writer.writerow([idx%NX+1, idx//NX+1, x, y, top, min(zs), max(zs), len(zs), mode])
    return pore_volume, depths, len(columns)


def _graph(out, active, regions):
    """Apply the TRANZ cap to ordinary K faces and test Darcy's edge list."""
    counts, sums, seen = Counter(), Counter(), set()
    capped = 0
    with (out/"darcy-connections.csv").open() as src, (out/"connections.csv").open("w", newline="") as dst:
        writer = csv.writer(dst)
        writer.writerow(["a", "b", "axis", "trans"])
        for row in csv.DictReader(src):
            a, b, axis = (int(row[key]) for key in ("a", "b", "axis"))
            trans = float(row["trans"])
            if (not (0 <= a < SIZE and 0 <= b < SIZE and active[a] and active[b])
                    or not isfinite(trans) or trans <= 0 or axis not in (0, 1, 2)):
                raise ValueError("Invalid Darcy link")
            di, dj = b%NX-a%NX, b//NX%NY-a//NX%NY
            if (di, dj) != ((1, 0), (0, 1), (0, 0))[axis] or (axis == 2 and b <= a):
                raise ValueError("Invalid Darcy face orientation")
            pair = a*SIZE+b
            if pair in seen:
                raise ValueError("Duplicate Darcy link")
            seen.add(pair)
            if axis == 2 and b-a == PLANE and trans > 2000:
                trans = 2000.
                capped += 1
            writer.writerow([a, b, axis, trans])
            if regions[a] != regions[b]:
                key = tuple(sorted((regions[a], regions[b])))
                counts[key] += 1
                sums[key] += trans
    with (out/"region_pairs.csv").open("w", newline="") as dst:
        writer = csv.writer(dst)
        writer.writerow(["fipnum_a", "fipnum_b", "links", "trans_sum"])
        for key in sorted(counts):
            writer.writerow([*key, counts[key], sums[key]])
    return len(seen), capped


def _reference(lines):
    """Collect the first balance table and still pass all lines to the well reader."""
    pv = {}
    def record():
        region = 0
        for line in lines:
            if len(pv) < 12:
                if b"FIPNUM  REPORT REGION" in line:
                    region = int(line.split()[-2])
                if b"PORV=" in line and b"RM3" in line:
                    pv[region] = float(line.split(b"PORV=")[1].split()[0])
            yield line
    return pv, record()


def _verify(pv, expected, depths, connections):
    if set(expected) != set(range(12)) or set(pv) != set(range(1, 12)):
        raise ValueError("Incomplete regional balances")
    errors = {r: pv[r]-expected[r] for r in pv}
    field_error = fsum(pv.values())-expected[0]
    largest = max(map(abs, errors.values()))
    if largest > 0.5 or abs(field_error) > 0.5:
        raise ValueError("Field or regional pore volume outside printed precision")
    cells = set()
    worst = 0.
    for row in connections:
        g = _index(row["i"], row["j"], row["k"])
        cells.add(g)
        if g not in depths or not isfinite(depths[g]):
            raise ValueError("Completion missing from grid")
        worst = max(worst, abs(depths[g]-row["depth_m"]))
    if worst > 0.05 + 1e-9:
        raise ValueError("Completion depth outside printed precision")
    return dict(field_error_rm3=field_error, worst_region_error_rm3=largest,
                completion_cells=len(cells), max_completion_depth_error_m=worst)


def build(archive, grdecl, binary, out, download=False, native_pinch=False):
    raw = verified_bytes(grdecl, URL, SHA256, 70_000_000, download=download)
    data = verified_bytes(archive, reference.URL, reference.SHA256, 25_000_000, download=download)
    with ZipFile(BytesIO(data)) as z, BufferedReader(z.open("VOLVE_2016.PRT")) as lines:
        fields, shifts, faults, factors = _properties(lines)
        regions = fields["FIPNUM"] = completions._regions(lines)
        heads, cells = completions._declarations(lines)
        expected, records = _reference(lines)
        _, connections = completions._tables(records, regions, heads, cells)
    out.mkdir(exist_ok=True, parents=True)
    deck = out/"static.DATA"
    start = _deck(deck, raw, fields, shifts, faults, factors)
    before = _run(binary, deck, out/"darcy-cells.csv")
    active = _mask(out/"darcy-cells.csv", fields["PORV"])
    if before["active_cells"] != 203522 or sum(active) != 183545:
        raise ValueError(f"Unexpected number of positive and active cells {before}, {sum(active)}")
    if native_pinch:
        # Keep ACTNUM distinct from low-PV removals. Darcy now applies the
        # cutoff, NOGAP and the full-domain K face edit itself.
        volumes = array("d", [0.])*SIZE
        with (out/"darcy-cells.csv").open() as stream:
            for row in csv.DictReader(stream):
                g = int(row["global"])
                volumes[g] = float(row["pv"])*fields["PORV"][g]
        with deck.open("r+b") as stream:
            stream.seek(-4, 2)
            if stream.read() != b"END\n":
                raise ValueError("Unexpected end of grid deck")
            stream.seek(-4, 2)
            _field(stream, "PORV", volumes)
            stream.write(b"MINPV\n50 /\nPINCH\n0.3 NOGAP /\nMAXVALUE\n TRANZ 2000 /\n/\nEND\n")
    else:
        with deck.open("r+b") as stream:
            stream.seek(start)
            _field(stream, "ACTNUM", active)
            stream.write(b"PINCH\n0.3 GAP 0.3 TOPBOT TOP /\nEND\n")
            stream.truncate()
    result = _run(binary, deck, out/"darcy-cells.csv", out/"darcy-connections.csv")
    factors = array("d", [1.])*SIZE if native_pinch else fields["PORV"]
    pv, depths, columns = _columns(out, regions, factors, active)
    checks = _verify(pv, expected, depths, connections)
    links, capped = _graph(out, active, regions)
    if (links != result["connections"] or result["active_cells"] != len(depths)
            or checks["completion_cells"] != 719 or len(connections) != 2214):
        raise ValueError("Unexpected graph or completion counts")
    return dict(dims=result["dims"], active_cells=len(depths), columns=columns, connections=links,
                minpv_removed_cells=before["active_cells"]-len(depths),
                edited_pv_rm3=fsum(pv.values()), region_pv_rm3=pv, **checks,
                capped_tranz=capped, darcy_grid_only=result, native_pinch=native_pinch,
                eclipse_pinch_connections=72, eclipse_nnc=29301)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=Path("target/volve/2016.zip"))
    p.add_argument("--grdecl", type=Path, default=Path("target/volve/reg/grid.grdecl"))
    p.add_argument("--binary", type=Path, default=Path("../darcy/target/release/darcy-init"))
    p.add_argument("--output", type=Path, default=Path("target/volve/grid"))
    p.add_argument("--download", action="store_true")
    p.add_argument("--native-pinch", action="store_true", help="Use Darcy's NOGAP, PORV and TRANZ support")
    args = p.parse_args()
    report = build(args.archive, args.grdecl, args.binary, args.output, args.download, args.native_pinch)
    text = json.dumps(report, indent=2, allow_nan=False)
    (args.output/"summary.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
