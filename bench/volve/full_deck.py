"""Assemble the 2016 Volve black-oil history from the archived keyword echo."""
import argparse
from datetime import date
from hashlib import sha256
from io import BufferedReader, BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from . import grid, reference
from .workbook import verified_bytes

HEADER = b"""RUNSPEC
DIMENS
108 100 63 /
OIL
WATER
GAS
DISGAS
METRIC
EQLDIMS
12 100 21 1 20 /
EQLOPTS
1* 1* 'THPRES' /
ENDSCALE
'NODIR' 'REVERS' 1 20 /
FAULTDIM
48096 /
TABDIMS
2 12 150 100 30 40 /
REGDIMS
26 2 1* 26 /
WELLDIMS
28 220 7 20 /
VFPPDIMS
20 20 20 20 20 5 /
VFPIDIMS
18 15 5 /
START
31 'DEC' 2007 /
UNIFOUT
UNIFIN
GRID
NEWTRAN
"""
REPORTING = b"""RPTSOL
'RESTART=2' /
SUMMARY
FPR
FOPR
FGPR
FWPR
FWIR
FOPT
FGPT
FWPT
FWIT
FOIP
FWIP
FGIP
WOPR
/
WWPR
/
WGPR
/
WWIR
/
WBHP
/
WTHP
/
SCHEDULE
RPTRST
'BASIC=2' /
"""


def echo(lines):
    """Flatten only echoed keyword records, never paths, comments or PRT diagnostics."""
    started = False
    for line in lines:
        if not line.startswith((b' 0:', b' 1:')):
            continue
        line = line[3:].split(b'--')[0].strip()
        if not started:
            started = line == b'ACTNUM'
        if not started or not line or line in (b'INCLUDE', b'ECHO', b'NOECHO'):
            continue
        first, slash, _ = line.partition(b'/')
        yield first.strip() + (b' /' if first and slash else slash)
        if line == b'END':
            return
    raise ValueError("Missing END of Volve keyword echo")


def until(rows, stop):
    for row in rows:
        if row == stop:
            return
        yield row
    raise ValueError(f"Missing {stop!r}")


def _skip(rows, stop):
    for _ in until(rows, stop):
        pass


def records(rows):
    """Keep reservoir and well inputs, drop passive tracers and replace output requests."""
    skipped = {b'ADDZCORN', b'WRFTPLT', b'WTRACER', b'TRACER', b'GLIFTOPT'}
    for row in rows:
        if row == b"1 'JAN' 2015 /":
            # PRT line 2355593 labels these five orphan ORAT records spurious.
            yield row
            if next(rows) != b'/':
                raise ValueError('Expected end of 1 JAN 2015 DATES')
            yield b'/'
            for suffix in (b'14', b'11B', b'15D', b'12', b'1C'):
                if next(rows).split()[:3] != [b"'P-F-"+suffix+b"'", b"'OPEN'", b"'ORAT'"]:
                    raise ValueError('Unexpected spurious history record')
        elif row in skipped:
            _skip(rows, b'/')
        elif row in (b'RPTGRID', b'RPTRST', b'RPTSCHED', b'PRIORITY', b'LIFTOPT'):
            if not next(rows).endswith(b'/'):
                raise ValueError(f"Unterminated {row!r}")
        elif row == b'RPTSOL':
            _skip(rows, b'SCHEDULE')
            yield from REPORTING.splitlines()
        elif row == b'TUNING':
            # ECLIPSE did not echo the records. Leave the simulators' defaults.
            continue
        elif row == b'SCALECRS':
            yield row
            yield b"'YES' /"
        elif row == b'EQUIL':
            yield row
            # Flow does not support the tilted subdivisions in item 9.
            # Keep the same count, using horizontal subdivisions in both codes.
            for _ in range(12):
                items = next(rows).split()
                if len(items) != 10 or items[-2:] != [b'20', b'/']:
                    raise ValueError("Unexpected original EQUIL")
                yield b' '.join([*items[:-2], b'-20', b'/'])
        elif row == b'ROCK':
            yield row
            for _ in range(12):
                yield next(rows)
            if next(rows).split() != [b'329', b'2.0E-5', b'/']:
                raise ValueError('Unexpected redundant thirteenth ROCK record')
        elif row == b'RSVD':
            yield row
            for i in range(13):
                for point in rows:
                    if i < 12:
                        yield point
                    if point.endswith(b'/'):
                        break
                else:
                    raise ValueError('Incomplete RSVD record')
        else:
            yield row


def assemble(source, grdecl):
    with ZipFile(BytesIO(source)) as archive:
        with BufferedReader(archive.open('VOLVE_2016.PRT')) as stream:
            _, shifts, _, _ = grid._properties(stream)
        with BufferedReader(archive.open('VOLVE_2016.PRT')) as stream:
            deck = b'\n'.join(records(echo(stream))) + b'\n'
    # The original geometry section is not echoed. Reapply the 2016 shifts
    # directly in ZCORN before replacing the export's superseded ACTNUM.
    geo = b''.join(grid._geometry(grdecl, shifts))
    geo = b'\n'.join(a for line in geo.splitlines() if (a := line.partition(b'--')[0].strip())
                     and a not in (b'ECHO', b'NOECHO')) + b'\n'
    return HEADER + geo + deck


def dates(schedule):
    result = [date(2007, 12, 31)]
    rows = iter(schedule.splitlines())
    for row in rows:
        if row != b'DATES':
            continue
        for entry in until(rows, b'/'):
            d, m, y, slash = entry.split()
            if slash != b'/':
                raise ValueError('Invalid date record')
            stamp = date(int(y), reference.MONTHS.index(m.strip(b"'").replace(b'JUL', b'JLY'))+1, int(d))
            if stamp <= result[-1]:
                raise ValueError('Report dates must increase')
            result.append(stamp)
    return [d.isoformat() for d in result]


def build(archive, grdecl, out, download=False):
    source = verified_bytes(archive, reference.URL, reference.SHA256, 25_000_000, download=download)
    geo = verified_bytes(grdecl, grid.URL, grid.SHA256, 70_000_000, download=download)
    deck = assemble(source, geo)
    schedule = deck.split(b'\nSCHEDULE\n')[1]
    calendar = dates(schedule)
    if len(calendar) != 340 or calendar[-1] != '2016-10-01':
        raise ValueError("Unexpected history length")
    out.mkdir(exist_ok=True, parents=True)
    (out / 'VOLVE.DATA').write_bytes(deck)
    (out / 'schedule.inc').write_bytes(schedule)
    stats = dict(sha256=sha256(deck).hexdigest(), prt_archive=reference.SHA256,
                 grdecl=grid.SHA256, reports=len(calendar)-1, dates=calendar)
    (out / 'deck.json').write_text(json.dumps(stats, indent=2)+'\n')
    return stats


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, default=Path('target/volve/2016.zip'))
    p.add_argument('--grdecl', type=Path, default=Path('target/volve/reg/grid.grdecl'))
    p.add_argument('--output', type=Path, default=Path('target/volve/deck'))
    p.add_argument('--download', action='store_true')
    args = p.parse_args()
    result = build(args.archive, args.grdecl, args.output, args.download)
    print(result['reports'], result['sha256'])
