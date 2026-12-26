"""Exercise the release replay gate without compiling either solver."""
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import check_packaged_examples as packaged


ROOT = Path(__file__).resolve().parents[2]


class PackagedExamplesTests(unittest.TestCase):
    def setUp(self):
        notebook = json.loads((ROOT / "examples/usage/Rumbal.ipynb").read_bytes())
        demos = [c for c in notebook["cells"] if c["cell_type"] == "code"][1:]
        self.listing = [f"{c['id']}   Demo" for c in demos]
        self.output = "".join(
            f"\n{c['id']}  |  Demo\n" + "".join(c["outputs"][0]["text"]) for c in demos
        )

    def test_every_packaged_result_must_match_the_notebook(self):
        packaged.check_walkthrough(ROOT, self.listing, self.output)
        header = "vertical_flood  |  Demo\n"
        for listing, output in (
            (self.listing[:-1], self.output),
            (self.listing[::-1], self.output),
            (self.listing, self.output.replace(header, header + "stale")),
            (self.listing, self.output + "unexpected"),
        ):
            with self.assertRaises(ValueError):
                packaged.check_walkthrough(ROOT, listing, output)

    @patch("check_packaged_examples.run_example")
    def test_incomplete_sweep_or_optimizer_fails_even_after_a_zero_exit(self, run):
        walkthrough = ["\n".join(self.listing), self.output]
        sweep = "separator_mpa,step_hours\n" + "".join(
            f"{p},{t}\n" for p in (2, 4, 6, 8, 9) for t in (24, 12, 6, 3)
        )
        run.side_effect = [*walkthrough, sweep.removesuffix("9,3\n")]
        with self.assertRaisesRegex(ValueError, "sweep"):
            packaged.check_examples(ROOT)
        run.side_effect = [*walkthrough, sweep, '{"backend":"cpu","cases":[]}']
        with self.assertRaisesRegex(ValueError, "optimizer"):
            packaged.check_examples(ROOT)
