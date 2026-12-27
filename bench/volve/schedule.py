"""Recover a Darcy schedule using the dated, resolved ECLIPSE well connections."""
import argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

from . import completions, full_deck


def intervals(schedule):
    """Group all changes at the beginning of each interval, before DATES."""
    rows = iter(schedule.decode('ascii').splitlines())
    period = defaultdict(list)
    resv = False
    for keyword in rows:
        if keyword == 'END':
            if period or next(rows, None):
                raise ValueError('Unexpected control after the last date')
            return
        if keyword == 'VFPINJ':
            # Neither VFP table is selected by this history. The first
            # WPIMULT immediately follows VFPPROD in the archived echo.
            for _ in full_deck.until(rows, 'WPIMULT'):
                pass
            keyword = 'WPIMULT'
        if keyword == 'RPTRST':
            if next(rows) != "'BASIC=2' /":
                raise ValueError('Unexpected Volve restart control')
        elif keyword == 'WHISTCTL':
            if next(rows) != 'RESV /':
                raise ValueError('Expected historical voidage control')
            resv = True
        elif keyword == 'WCONHIST':
            for row in full_deck.until(rows, '/'):
                fields = row.split()
                if fields[2] != "'ORAT'" or (not resv and any(map(Decimal, fields[3:6]))):
                    raise ValueError(f'Unexpected WCONHIST {row}')
                period[keyword].append(row.replace("'ORAT'", "'RESV'") if resv else row)
        elif keyword in ('WELSPECS', 'COMPDAT', 'COMPORD', 'WPIMULT', 'WEFAC',
                         'GRUPTREE', 'WCONINJE', 'GCONINJE', 'DATES'):
            period[keyword].extend(full_deck.until(rows, '/'))
        else:
            raise ValueError(f'Unexpected Volve keyword {keyword}')
        if keyword == 'DATES':
            if len(period[keyword]) != 1:
                raise ValueError('Expected one date per Volve control interval')
            yield period
            period = defaultdict(list)
    raise ValueError('Unterminated schedule')


def connections(rows, efficiency):
    """The printed factors are post-WPIMULT, before availability scaling."""
    for r in rows:
        wi = Decimal(str(r['cf_cp_m3_day_bar']))
        if wi == 0 and r['status'] == 'SHUT':
            # Rounded to zero at the PRT precision, no transmissible path.
            continue
        if wi <= 0:
            raise ValueError(f"Missing positive connection factor for {r['well']}")
        i, j, k = r['i'], r['j'], r['k']
        yield f"'{r['well']}' {i} {j} {k} {k} {r['status']} 1* {wi*efficiency} /"


def convert(schedule, snapshots):
    dates = full_deck.dates(schedule)
    changes = defaultdict(lambda: defaultdict(list))
    for r in snapshots:
        changes[r['date']][r['well']].append(r)
    lines = ['RPTRST', '2 /']

    def emit(keyword, rows):
        values = list(rows)
        if values:
            lines.extend([keyword, *values, '/'])

    declared, perfs, efficiency, injection = {}, {}, {}, {}
    for day, period in zip(dates[:-1], intervals(schedule), strict=True):
        emit('GRUPTREE', period['GRUPTREE'])
        emit('WELSPECS', period['WELSPECS'])
        new = [row.split()[0].strip("'") for row in period['WELSPECS']]
        declared.update(dict.fromkeys(new))
        emit('WELOPEN', (f"'{name}' SHUT /" for name in new))
        order = {}
        for row in period['COMPORD']:
            pattern, mode, slash = row.split()
            prefix = pattern.strip("'")
            if mode != 'INPUT' or slash != '/' or not prefix.endswith('*'):
                raise ValueError(f'Unexpected COMPORD {row}')
            for name in declared:
                if name.startswith(prefix[:-1]):
                    order[name] = f"'{name}' INPUT /"
        emit('COMPORD', order.values())

        # WEFAC affects the cell source, not the instantaneous flowing
        # pressure. Scale both WI and the corresponding active rate target.
        # An efficiency change can occur while the previous rate persists.
        revised = changes.pop(day, {})
        for key in ('COMPDAT', 'WPIMULT'):
            for row in period[key]:
                if row.split()[0].strip("'") not in revised:
                    raise ValueError(f'No matching {key} snapshot at {day}')
        perfs.update(revised)
        changed = dict.fromkeys(revised)
        controls = {}
        for row in period['WEFAC']:
            name, factor, slash = row.split()
            name = name.strip("'")
            if slash != '/' or Decimal(factor) <= 0:
                raise ValueError(f'Unexpected WEFAC {row}')
            efficiency[name] = Decimal(factor)
            changed[name] = None
            if name in injection:
                controls[name] = injection[name]
        emit('COMPDAT', (row for name in changed
                         for row in connections(perfs[name], efficiency.get(name, 1))))
        for row in period['WCONHIST']:
            fields = row.split()
            name = fields[0].strip("'")
            if name in efficiency and any(map(Decimal, fields[3:6])):
                raise ValueError(f'Unexpected WCONHIST {row}')
            injection.pop(name, None)
            controls.pop(name, None)
        emit('WCONHIST', period['WCONHIST'])
        for row in period['WCONINJE']:
            name, phase, status, mode, q, defaults, slash = row.split()
            if (phase, status, mode, defaults, slash) != ("'WATER'", '1*', "'RATE'", '5*', '/'):
                raise ValueError(f'Unexpected WCONINJE {row}')
            name = name.strip("'")
            injection[name] = controls[name] = Decimal(q)
        emit('WCONINJE', (f"'{name}' WATER OPEN RATE {q*efficiency.get(name, 1)} /"
                          for name, q in controls.items()))
        for row in period['GCONINJE']:
            if row.split() != "'FIELD' 'WAT' 'RATE' 17000 1* 1* 1.0 /".split():
                raise ValueError(f'Unexpected GCONINJE {row}')
            emit('GCONINJE', ["'FIELD' WAT RATE 17000 /"])
        emit('DATES', period['DATES'])
    if changes:
        raise ValueError(f'Unmatched connection dates {list(changes)}')
    return ('\n'.join([*lines, 'END'])+'\n').encode('ascii')


def build(archive, source, destination):
    data = convert(source.read_bytes(), completions.load(archive)['connections'])
    destination.parent.mkdir(exist_ok=True, parents=True)
    destination.write_bytes(data)
    print(len(full_deck.dates(data))-1, 'reports in', destination)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, default=Path('target/volve/2016.zip'))
    p.add_argument('--source', type=Path, default=Path('target/volve/deck/schedule.inc'))
    p.add_argument('--output', type=Path, default=Path('target/volve/fullgrid/DARCY.SCH'))
    args = p.parse_args()
    build(args.archive, args.source, args.output)
