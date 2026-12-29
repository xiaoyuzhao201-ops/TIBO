import json
import unittest
from pathlib import Path

from tibo.residual import assemble, compare, filter_graph, grade, windows

SAMPLE = json.loads((Path(__file__).parent / "fixtures/g64/windows.json").read_text())


class ResidualTests(unittest.TestCase):
    def test_no_reordering(self):
        old = {i: tuple(c) for i, *c in SAMPLE["base"]}
        new = {i: tuple(c) for i, *c in SAMPLE["alternate"]}
        w = windows(old, new)
        self.assertEqual(w["shares_only"], {i: new[i] for i in old})
        self.assertEqual(w["scope_only"], {**old, 5: new[5]})
        self.assertEqual(grade(w["shares_only"])["half1"], "missing")
        self.assertEqual(grade(w["shares_only"])["vote"], "mixed")
        self.assertFalse(compare((2, 0, 2, 0), old[0]))
        self.assertTrue(compare(new[0], old[0]))
        with self.assertRaises(ValueError):
            windows(new, old)

    def test_edges(self):
        self.assertEqual(filter_graph(set(map(tuple, SAMPLE["edges"])), {2}), {(3, 4)})

    def test_replay(self):
        r = assemble()
        self.assertEqual(len(r["edges"]), 59)
        self.assertIn("z24-retained\t30\t4\t30\t0\t26\t0", r["summary.tsv"])
        self.assertIn("z24-raw\t22\t3\t22\t0\t19\t0", r["summary.tsv"])
