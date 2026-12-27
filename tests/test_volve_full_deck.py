"""Small deck conversion invariants, with an opt-in archived history replay."""

from decimal import Decimal as D
from io import BytesIO
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from bench.volve import completions, dynamic, full_deck, schedule, threshold_replay


class VolveDeckTests(unittest.TestCase):
    def test_echo_ignores_diagnostics_and_stops_at_end(self):
        rows = BytesIO(b""" 0: INCLUDE
 0: -- ACTNUM
 1: ACTNUM
 @--NOT A KEYWORD
 1: 1 0 / annotation
 0: -- PORV
 0: INCLUDE
 1: PORO
 1: .23 .17 /
 0: END
 0: ERROR
""")
        self.assertEqual(list(full_deck.echo(rows)), [
            b'ACTNUM', b'1 0 /', b'PORO', b'.23 .17 /', b'END'])
        with self.assertRaisesRegex(ValueError, 'Missing END'):
            list(full_deck.echo([b' 0: ACTNUM']))

    def test_equil_preserves_contacts_and_subdivision_count(self):
        row = b'3100 330 3030 0 500 0 1 1 20 /'
        records = list(full_deck.records(iter([b'EQUIL', *([row]*12), b'END'])))
        self.assertEqual(records, [b'EQUIL', *([row.replace(b' 20 /', b' -20 /')]*12), b'END'])
        with self.assertRaisesRegex(ValueError, 'EQUIL'):
            list(full_deck.records(iter([b'EQUIL', row.replace(b' 20 /', b' 0 /')])))

    def test_orphan_rates_ignored_as_in_archived_simulator_warning(self):
        dates = [b'DATES', b"1 'JAN' 2015 /", b'/']
        orphan = [f"'P-F-{w}' 'OPEN' 'ORAT' 42 1 2 /".encode()
                  for w in ('14', '11B', '15D', '12', '1C')]
        following = [b'DATES', b"4 'JAN' 2015 /", b'/', b'END']
        records = list(full_deck.records(iter(dates + orphan + following)))
        self.assertEqual(records, dates + following)
        self.assertEqual(full_deck.dates(b'\n'.join(records)),
                         ['2007-12-31', '2015-01-01', '2015-01-04'])
        with self.assertRaisesRegex(ValueError, 'spurious'):
            list(full_deck.records(iter(dates + orphan[1:] + following)))
        with self.assertRaisesRegex(ValueError, 'increase'):
            full_deck.dates(b'\n'.join(dates + dates))

    def test_merge_preserves_both_sets_of_knots_and_residual_scaling(self):
        # Residual oil saturation 0.25 implies a pivot at water fraction
        # 0.75. Raw krw at the pivot is 0.5. Raise that to 0.6 while
        # preserving maximum krw=1, Pc and the unscaled oil curve.
        oil = [(D(0), D(0)), (D('.25'), D(0)), (D(1), D(1))]
        phase = [(D(0), D(0), D(4)), (D('.5'), D('.25'), D(2)),
                 (D('.875'), D('.625'), D('.5')), (D(1), D(1), D(0))]
        rows = list(dynamic.pair(oil, phase, 1, D('.6')))
        self.assertEqual([row[0] for row in rows], list(map(D, ['0', '.5', '.75', '.875', '1'])))
        self.assertEqual([row[1] for row in rows], list(map(D, ['0', '.3', '.6', '.7', '1'])))
        self.assertEqual(rows[1][2], D(1)/3)
        self.assertEqual(rows[2][2:], (D(0), D(1)))
        with self.assertRaisesRegex(ValueError, 'increasing'):
            list(dynamic.pair(oil, phase[1:], 1, D('.6')))
        with self.assertRaisesRegex(ValueError, 'scaling'):
            list(dynamic.pair(oil, phase, 1, D(1)))

    def test_relative_permeability_cutoff_precedes_merging_and_scaling(self):
        # At Sw=.7 the oil curve gets a new knot, whose interpolated
        # permeability is below the source cutoff but still positive.
        oil = [(D(0), D(0)), (D('.2'), D('1e-6')),
               (D('.5'), D('1.5e-6')), (D(1), D(1))]
        phase = [(D(0), D(0), D(1)), (D('.2'), D('1e-7'), D('5e-7')),
                 (D('.7'), D('.4'), D(0)), (D(1), D(1), D(0))]
        by_sw = {s: (krw, kro, pc) for s, krw, kro, pc in
                 dynamic.pair(oil, phase, 1, D('.6'))}
        self.assertEqual(by_sw[D('.2')][0::2], (D(0), D('5e-7')))
        self.assertEqual(by_sw[D('.7')][1], D('5e-7'))
        self.assertEqual(by_sw[D('.8')], (D('.6'), D(0), D(0)))

    def test_dated_controls_and_efficiency_without_repeating_wpimult(self):
        source = b"""WELSPECS
'P-1' FIELD 1 1 /
'I-1' FIELD 1 1 /
/
COMPDAT
'P-1' 1 1 2 2 OPEN /
'I-1' 1 1 1 1 OPEN /
/
COMPORD
'P-*' INPUT /
/
WPIMULT
'P-1' 0.5 /
/
WCONHIST
'P-1' 'OPEN' 'ORAT' 0 0 0 /
/
WHISTCTL
RESV /
WEFAC
'I-1' 0.95 /
/
WCONINJE
'I-1' 'WATER' 1* 'RATE' 100 5* /
/
DATES
1 'JAN' 2008 /
/
WEFAC
'I-1' 1.01 /
/
COMPDAT
'P-1' 1 1 2 2 SHUT /
/
WCONHIST
'P-1' 'SHUT' 'ORAT' 30 15 20 3* 277 /
/
DATES
3 'JAN' 2008 /
/
END
"""
        perf = dict(date='2007-12-31', well='P-1', i=1, j=1, k=2, status='OPEN',
                    cf_cp_m3_day_bar=7)
        links = [perf, dict(perf, well='I-1', k=1, cf_cp_m3_day_bar=5),
                 dict(perf, date='2008-01-01', status='SHUT')]
        result = schedule.convert(source, links)
        self.assertEqual(full_deck.dates(result), full_deck.dates(source))
        first, second, _ = result.split(b'DATES')
        self.assertIn(b"'P-1' INPUT /", first)
        self.assertIn(b"'P-1' 1 1 2 2 OPEN 1* 7 /", first)
        self.assertIn(b"'P-1' 1 1 2 2 SHUT 1* 7 /", second)
        self.assertIn(b"'OPEN' 'ORAT' 0 0 0", first)
        self.assertIn(b"'SHUT' 'RESV' 30 15 20 3* 277 /", second)
        self.assertIn(b"OPEN 1* 4.75 /", first)
        self.assertIn(b"WATER OPEN RATE 95.00 /", first)
        self.assertIn(b"OPEN 1* 5.05 /", second)
        self.assertIn(b"WATER OPEN RATE 101.00 /", second)
        with self.assertRaisesRegex(ValueError, 'No matching COMPDAT'):
            schedule.convert(source, links[:-1])
        with self.assertRaisesRegex(ValueError, 'positive connection'):
            schedule.convert(source, [dict(perf, cf_cp_m3_day_bar=0), *links[1:]])
        with self.assertRaisesRegex(ValueError, 'WCONINJE'):
            schedule.convert(source.replace(b"'RATE'", b"'BHP'"), links)

    def test_threshold_replay_preserves_independent_input_and_rejects_wrong_clock(self):
        pressures = [0.]*144
        pressures[1] = pressures[12] = 2.25
        head = [0, 0, 1, *([0]*5), 108, 100, 63, 183545]
        arrays = [('SEQNUM', [1]), ('INTEHEAD', head), ('DOUBHEAD', [0.]),
                  ('THRESHPR', pressures)]
        original = b'RUNSPEC\nTHPRES\n1 2 /\n2 1 /\n1 3 /\n/\nRSVD\n/\nSCHEDULE\nWCONHIST\n/\nEND\n'
        with TemporaryDirectory() as tmp, patch.object(threshold_replay, 'arrays', return_value=arrays):
            source = Path(tmp)/'VOLVE.DATA'
            source.write_bytes(original)
            restart = Path(tmp)/'VOLVE.UNRST'
            replay = threshold_replay.build(source, restart)
            self.assertEqual(source.read_bytes(), original)
            self.assertEqual(replay.read_bytes(), original.replace(
                b'1 2 /\n2 1 /\n1 3 /', b'1 2 2.25 /\n2 1 2.25 /\n1 3 0.0 /'))
            pressures[12] = 3.
            with self.assertRaisesRegex(ValueError, 'symmetric'):
                threshold_replay.initial_thresholds(restart)
            arrays[2] = ('DOUBHEAD', [1.])
            with self.assertRaisesRegex(ValueError, 'day zero'):
                threshold_replay.initial_thresholds(restart)

    @unittest.skipUnless(os.getenv('VOLVE_PRT_ZIP') and os.getenv('VOLVE_GRDECL'),
                         'Set VOLVE_PRT_ZIP and VOLVE_GRDECL to replay the public deck')
    def test_archived_history(self):
        archive = Path(os.environ['VOLVE_PRT_ZIP'])
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            meta = full_deck.build(archive, Path(os.environ['VOLVE_GRDECL']), folder)
            flow = (folder/'VOLVE.DATA').read_bytes()
            history = (folder/'schedule.inc').read_bytes()
            translated = schedule.convert(history, completions.load(archive)['connections'])
            self.assertEqual(meta['reports'], 339)
            self.assertEqual(meta['dates'], full_deck.dates(translated))
            self.assertEqual(meta['dates'][-1], '2016-10-01')
            # A placeholder GRID isolates the fluid and schedule conversion.
            darcy = dynamic.assemble(flow, b'RUNSPEC\nGRID\nEND\n', translated)
            self.assertIn(b"\nPINCH\n0.3  'NOGAP' /", flow)
            self.assertIn(b'\nPVDG\n', darcy)
            self.assertNotIn(b'\nPVTG\n', darcy)
            self.assertIn(b'\nSOWCR\n', darcy)
            self.assertIn(b'\nTOLCRIT\n0 /\n', darcy)
            for name, sat, kr in [(b'SWOF', b'0.798025', b'0.6'),
                                  (b'SGOF', b'0.824', b'0.7')]:
                tables = darcy.split(b'\n'+name+b'\n', 1)[1].split(b'/', 2)[:2]
                for table in tables:
                    rows = [r.split() for r in table.splitlines() if r.strip()]
                    first = next(r for r in rows if float(r[2]) == 0)
                    self.assertEqual(first[:3], [sat, kr, b'0.0'])
            self.assertIn(b'\nSWOF\n', darcy)
            self.assertIn(b'\nSGOF\n', darcy)
            self.assertIn(b'\nTHPRES\n', darcy)
            self.assertNotIn(b'\nWPIMULT\n', translated)
            self.assertIn(b"WATER OPEN RATE 2229.40800 /", translated)
            self.assertTrue(darcy.endswith(b'SCHEDULE\n'+translated))
