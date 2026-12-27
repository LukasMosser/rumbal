"""Translate Volve's family-II curves and equilibrium data into a full Darcy METRIC input."""
import argparse
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

from . import full_deck

# Flow 2024.10 default for the reconstructed family-II source deck.
TOLCRIT = Decimal("1e-6")


def interpolate(points, x, component):
    if x < points[0][0] or x > points[-1][0]:
        raise ValueError("Saturation outside curve")
    for a, b in zip(points, points[1:]):
        if a[0] <= x <= b[0]:
            return a[component]+(b[component]-a[component])*(x-a[0])/(b[0]-a[0])
    raise ValueError("No saturation interval")


def pair(oil, phase, col, endpoint):
    """Merge all knots and scale the displacing phase at residual oil.

    Both original curves cover [0, 1]. Connate water on this unscaled
    axis is zero. The deck separately sets the *scaled* SWL for each cell.
    """
    for curve in (oil, phase):
        if curve[0][0] != 0 or curve[-1][0] != 1 or any(a[0] >= b[0] for a, b in zip(curve, curve[1:])):
            raise ValueError("Expected increasing saturations from zero to one")

    # Apply the mobility cutoff to original kr columns only. The union
    # adds interpolated knots which can be positive below the cutoff.
    def mobile(kr):
        if kr < 0:
            raise ValueError("Negative relative permeability")
        return kr if kr > TOLCRIT else Decimal(0)

    oil = [(p[0], mobile(p[col])) for p in oil]
    pivot = 1 - max(s for s, kr in oil if kr == 0)
    # The vertical scaling denominator uses the original displacing curve.
    k = interpolate(phase, pivot, 1)
    phase = [(s, mobile(kr), pc) for s, kr, pc in phase]
    maximum = phase[-1][1]
    if not 0 < k < maximum or not 0 < endpoint < maximum:
        raise ValueError("Degenerate vertical scaling")
    knots = sorted({1-p[0] for p in oil} | {p[0] for p in phase})
    for x in knots:
        raw = interpolate(phase, x, 1)
        if x <= pivot:
            kr = raw * endpoint / k
        else:
            kr = endpoint + (raw-k)*(maximum-endpoint)/(maximum-k)
        yield (x, kr, interpolate(oil, 1-x, 1), interpolate(phase, x, 2))


def paired(block):
    groups = {}
    lines = iter(block.splitlines())
    for key in (b'SOF3', b'SGFN', b'SWFN'):
        if next(lines) != key:
            raise ValueError(f"Missing {key!r}")
        groups[key] = []
        for _ in range(2):
            vals = []
            for line in lines:
                vals.extend(Decimal(x.decode()) for x in line.rstrip(b'/').split())
                if line.endswith(b'/'):
                    break
            if len(vals) % 3:
                raise ValueError(f"Invalid {key!r} columns")
            groups[key].append([vals[i:i+3] for i in range(0, len(vals), 3)])
    if next(lines, None):
        raise ValueError("Unconsumed saturation curves")
    output = []
    for key, source, col, kr in (('SWOF', b'SWFN', 1, '0.6'), ('SGOF', b'SGFN', 2, '0.7')):
        output.append(key)
        for oil, displacing in zip(groups[b'SOF3'], groups[source], strict=True):
            rows = pair(oil, displacing, col, Decimal(kr))
            output.extend(' '.join(str(float(x)) for x in row) for row in rows)
            output.append('/')
    return ('\n'.join(output)+'\n').encode()


def assemble(flow, static, schedule):
    if not flow.startswith(full_deck.HEADER) or not static.endswith(b'\nEND\n'):
        raise ValueError("Expected reconstructed Volve deck and static Darcy grid")
    header = full_deck.HEADER.replace(b'12 100 21', b'12 2000 21')
    g = static.split(b'\nGRID\n')[1].removesuffix(b'END\n')
    # The static grid already includes corrected EQLNUM and FIPNUM,
    # which are identical to the corrected PVTNUM here.
    props = flow.split(b'\nPROPS\n')[1].split(b'\nREGIONS\n')[0]
    if b'TOLCRIT' in props.upper().split():
        raise ValueError("Expected the default TOLCRIT in the Volve source")
    fluids, functions = props.split(b'\nSOF3\n')
    functions, endpoints = functions.split(b'\nSWL\n')
    functions = paired(b'SOF3\n'+functions)
    endpoints, override = endpoints.split(b'\nKRWR\n')
    _, edits = override.split(b'\nEQUALS\n')
    krw, krg, rest = edits.split(b'\n', 2)
    for record, key, value in [(krw, b"'KRWR'", b'0.6'), (krg, b"'KRGR'", b'0.7')]:
        if record.split() != [key, value, *b"1 108 1 100 1 63 /".split()]:
            raise ValueError("Expected a constant residual permeability across Volve")
    satnum = flow.split(b'\nEQLNUM\n')[1].split(b'\nEQUALS\n')[1]
    solution = flow.split(b'\nSOLUTION\n')[1].split(b'\nRPTSOL\n')[0]
    return b'\n'.join([header, g, b'PROPS', fluids, b'TOLCRIT\n0 /', functions, b'SWL', endpoints,
                       b'EQUALS', rest, b'REGIONS', b'COPY', b'FIPNUM PVTNUM /', b'/',
                       b'EQUALS', satnum, b'SOLUTION', solution, b'SCHEDULE', schedule])


def build(flow, folder):
    path = folder/'DARCY.SCH'
    schedule = path.read_bytes() if path.exists() else b'END\n'
    data = assemble(flow.read_bytes(), (folder/'static.DATA').read_bytes(), schedule)
    (folder/'VOLVE.DATA').write_bytes(data)
    print('Darcy schedule' if path.exists() else 'Initialization only', sha256(data).hexdigest())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--flow', type=Path, default=Path('target/volve/deck/VOLVE.DATA'))
    p.add_argument('--folder', type=Path, default=Path('target/volve/fullgrid'))
    args = p.parse_args()
    build(args.flow, args.folder)
