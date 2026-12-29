"""The clipped computation must keep endpoint ties and prove its applicability."""

import json
import unittest

from study.g62.independent import pareto
from study.g62.independent.census import pack
from study.g62.independent.slices import restrict
from tibo import ROOT

DATA = json.loads((ROOT / "tests/fixtures/g62/windows.json").read_text())


class WindowTests(unittest.TestCase):
    def test_dominated_and_collinear_lines(self):
        values = list(map(tuple, DATA["ties"]))
        for fixed in (True, False):
            with restrict(2, 1, fixed):
                self.assertEqual(pareto.supported(values), tuple(values[:3]))
                with self.assertRaises(ValueError):
                    with restrict(1, 1):
                        pass
        self.assertIsNone(pareto.WINDOW)
        with restrict(3, 1):
            self.assertEqual(pareto.supported(values), tuple(values[:1]))
        with restrict(1, 1, True):
            self.assertEqual(pareto.supported(values), tuple(values[2:3]))

    def test_sliced_against_full_and_fail_closed(self):
        cfg = DATA["parent"], DATA["fixed"], {}, {0: {}}
        for measure in ("pairs", "trees"):
            full = pack(cfg, DATA["labels"], measure)
            for m in (1, 2):
                self.assertEqual(pack(cfg, DATA["labels"], measure, m), full)
                with self.assertRaisesRegex(ValueError, "cannot omit lower domain"):
                    pack(cfg, {}, measure, m)
                self.assertIsNone(pareto.WINDOW)
                self.assertEqual(pack(cfg, DATA["labels"], measure), full)
