"""Isolate transient errors by replaying Flow's resolved day-zero THPRES in a separate Darcy deck."""
import argparse
from hashlib import sha256
from math import isfinite
from mmap import ACCESS_READ, mmap
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from .flow_compare import arrays


def initial_thresholds(path):
    """Read one symmetric 12 by 12 pressure matrix in bar, including unused region 12."""
    initial = {}
    for key, values in arrays(path, {'SEQNUM', 'INTEHEAD', 'DOUBHEAD', 'THRESHPR'}):
        if key == 'SEQNUM' and initial:
            break
        if key in initial:
            raise ValueError(f'Repeated {key} in first restart')
        initial[key] = values
        if key == 'THRESHPR':
            break
    head = initial.get('INTEHEAD', ())
    if ('SEQNUM' not in initial or len(head) < 12 or head[2] != 1
            or tuple(head[8:12]) != (108, 100, 63, 183545)
            or tuple(initial.get('DOUBHEAD', ())[:1]) != (0.,)):
        raise ValueError('Expected Volve METRIC restart at day zero')
    pressures = initial.get('THRESHPR', ())
    if len(pressures) != 144 or any(not isfinite(p) or p < 0 for p in pressures):
        raise ValueError('Missing or invalid Volve THRESHPR')
    if any(pressures[i*12+i] for i in range(12)) or any(
            pressures[i*12+j] != pressures[j*12+i] for i in range(12) for j in range(i)):
        raise ValueError('Expected symmetric THRESHPR with zero diagonal')
    return pressures


def explicit(rows, pressures):
    """Fill the original region pairs only. Preserve zero and reverse entries."""
    pairs, result = set(), []
    for row in rows.splitlines():
        a, b, slash = row.split()
        i, j = int(a)-1, int(b)-1
        if not (0 <= i < 12 and 0 <= j < 12 and i != j and slash == b'/'):
            raise ValueError(f'Unexpected default THPRES row {row!r}')
        pairs.add((i, j))
        result.append(f'{i+1} {j+1} {pressures[i*12+j]} /'.encode())
    if not pairs or any(p and divmod(index, 12) not in pairs
                        for index, p in enumerate(pressures)):
        raise ValueError('Flow THRESHPR disagrees with Darcy region pairs')
    return b'\n'.join(result)


def build(deck, restart):
    pressures = initial_thresholds(restart)
    dest = deck.with_name('VOLVE-THPRES.DATA')
    if deck.resolve() == dest.resolve():
        raise ValueError('Supply the independent Darcy deck as input')
    # THPRES is near the end of the file. Clone the unchanged prefix on
    # copy-on-write filesystems and rewrite only the small solution/schedule
    # tail. A hard link would also edit the independent experiment.
    with TemporaryDirectory(dir=deck.parent) as tmp:
        scratch = Path(tmp)/dest.name
        if sys.platform == 'darwin':
            subprocess.run(['cp', '-c', deck.resolve(), scratch], check=True)
        elif sys.platform.startswith('linux'):
            subprocess.run(['cp', '--reflink=auto', deck.resolve(), scratch], check=True)
        else:
            shutil.copyfile(deck, scratch)
        with scratch.open('r+b') as f:
            with mmap(f.fileno(), 0, access=ACCESS_READ) as m:
                start = m.rfind(b'\nTHPRES\n')
                offset = start + len(b'\nTHPRES\n')
                end = m.find(b'\n/\nRSVD\n', offset)
                if start < 0 or end < 0:
                    raise ValueError('Missing Volve THPRES before RSVD')
                body = explicit(m[offset:end], pressures)
                tail = m[end:]
                if b'\nSCHEDULE\n' not in tail or b'\nWCONHIST\n' not in tail:
                    raise ValueError('Expected a Darcy deck with history controls')
            f.seek(offset)
            f.write(body+tail)
            f.truncate()
        scratch.replace(dest)
    with dest.open('rb') as f, mmap(f.fileno(), 0, access=ACCESS_READ) as m:
        print(dest, sha256(m).hexdigest())
    return dest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--deck', type=Path, default=Path('target/volve/fullgrid/VOLVE.DATA'))
    p.add_argument('--restart', type=Path, default=Path('target/volve/flow/VOLVE.UNRST'))
    args = p.parse_args()
    build(args.deck, args.restart)
