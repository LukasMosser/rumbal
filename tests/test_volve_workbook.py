"""Offline tests of Volve daily data and monthly reconciliation."""

from datetime import date
from hashlib import sha256
from io import BytesIO
from math import fsum
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from bench.volve import workbook


def fixture(duplicate=False):
    """Only the XML cells used by the workbook reader, including a hidden month."""
    strings = ["NULL", "15/9-F-X", "production", "WI", "From simulator"]

    def row(cells):
        tags = []
        for column, value in cells.items():
            kind = ""
            if isinstance(value, str):
                kind = ' t="s"'
                value = strings.index(value)
            tags.append(f'<c r="{column}1"{kind}><v>{value}</v></c>')
        return '<row hidden="1">' + "".join(tags) + "</row>"

    first = dict(A=39490, D=strings[1], W="production", X="WI", I=12, J="NULL",
                 P=28, S=40, T=100, U=-3, V="NULL")
    second = first if duplicate else dict(first, A=39491, I=0, J=0, S=1, T=0, U=4)
    month = dict(A=strings[1], C=2008, D=2, E=12, F=41, G=102, H=1, J=0)
    data = BytesIO()
    with ZipFile(data, "w") as book:
        names = "".join(f"<si><t>{s}</t></si>" for s in strings)
        book.writestr("xl/sharedStrings.xml", f"<sst>{names}</sst>")
        for i, sheet in enumerate(([first, second], [month, {"E": "From simulator"}]), 1):
            content = "".join(row(item) for item in sheet)
            book.writestr(f"xl/worksheets/sheet{i}.xml",
                          f'<worksheet xmlns="urn:test"><row/>{content}</worksheet>')
    return data.getvalue()


class VolveWorkbook(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "production.xlsx"

    def test_signed_corrections_roles_hours_and_nulls(self):
        data = fixture()
        with patch.object(workbook, "SHA256", sha256(data).hexdigest()), \
                patch.object(workbook, "urlopen", return_value=BytesIO(data)) as fetch:
            rows, audit = workbook.load(self.path, download=True)
            self.assertEqual(workbook.load(self.path, download=True), (rows, audit))
            fetch.assert_called_once()
        self.assertEqual(rows[0], workbook.Row(date(2008, 2, 12), "15/9-F-X", True,
                                              12, 40, -3, 100, None, None, 28))
        self.assertEqual(rows[1].dhp, 0)
        self.assertEqual(audit["volume_without_positive_hours"], 1)
        self.assertEqual(audit["flow_kind_well_type_conflicts"], 2)
        self.assertEqual(audit["columns"]["water"]["negative_sum"], -3)
        check = audit["monthly_check"]
        self.assertEqual(check["gas"]["worst_daily_minus_monthly"], -2)
        self.assertEqual(check["water"]["worst_daily_minus_monthly"], 0)
        self.assertEqual(check["injection"]["unpaired"], [
            {"well_month": "15/9-F-X 2008-02", "daily": None, "monthly": 0}
        ])

    def test_no_implicit_fetch_or_unverified_cache(self):
        with patch.object(workbook, "urlopen", return_value=BytesIO(b"invalid")) as fetch:
            with self.assertRaises(FileNotFoundError):
                workbook.load(self.path)
            fetch.assert_not_called()
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                workbook.load(self.path, download=True)
            self.assertFalse(self.path.exists())
            self.path.write_bytes(b"local")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                workbook.load(self.path, download=True)
            self.assertEqual(self.path.read_bytes(), b"local")
            fetch.assert_called_once()

    def test_reject_duplicate_daily_volume(self):
        data = fixture(duplicate=True)
        self.path.write_bytes(data)
        with patch.object(workbook, "SHA256", sha256(data).hexdigest()):
            with self.assertRaisesRegex(ValueError, "Duplicate Volve"):
                workbook.load(self.path)

    @unittest.skipUnless(os.getenv("VOLVE_XLSX"), "Set VOLVE_XLSX to the pinned production workbook")
    def test_original_workbook(self):
        rows, audit = workbook.load(Path(os.environ["VOLVE_XLSX"]))
        self.assertEqual(len(rows), 15634)
        self.assertEqual(audit["well_months"], 526)
        self.assertEqual(audit["flow_kind_well_type_conflicts"], 18)
        self.assertAlmostEqual(fsum(r.oil or 0 for r in rows), 10037080.61)
        self.assertAlmostEqual(fsum(r.water or 0 for r in rows), 15318578.35)
        self.assertAlmostEqual(fsum(r.gas or 0 for r in rows), 1475370435.94)
        self.assertAlmostEqual(fsum(r.injection or 0 for r in rows), 30330133.53109753)
        for value in audit["monthly_check"].values():
            self.assertLess(abs(value["worst_daily_minus_monthly"]), 1e-9)
        self.assertEqual(audit["monthly_check"]["injection"]["unpaired"], [
            {"well_month": "15/9-F-4 2008-03", "daily": None, "monthly": 0}
        ])
