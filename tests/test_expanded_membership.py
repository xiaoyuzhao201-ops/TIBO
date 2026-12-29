import unittest
from collections import Counter

from tibo.benchmark import deliver
from tibo.expanded_membership import HOME, assemble
from tibo.systematics import rows


class ExpandedTests(unittest.TestCase):
    def test_whole_projection(self):
        deliver(HOME / "results", assemble(), True)
        (r,) = rows(HOME / "results/summary.tsv")
        self.assertEqual(
            (r["blocks"], r["nodes"], r["variables"]), ("5", "726", "2364")
        )
        self.assertEqual(int(r["joint"]), 575 * 137 * 493 * 590 * 574)
        self.assertEqual(r["prior_extension"], r["max_extension"])
        self.assertEqual(int(r["min_extension"]), 137)
        hist = {
            int(a["extensions"]): int(a["configurations"])
            for a in rows(HOME / "results/histogram.tsv")
        }
        self.assertEqual(sum(hist.values()), 28**4)
        self.assertEqual(hist[max(hist)], 1)
        self.assertEqual(sum(x * y for x, y in hist.items()), int(r["joint"]))

    def test_boundary(self):
        crossings = [
            r
            for r in rows(HOME / "results/boundary.tsv.gz")
            if r["other_block"] != r["block"]
        ]
        self.assertEqual(Counter(r["relation"] for r in crossings), {"requires": 118})
        self.assertEqual(len({r["other_block"] for r in crossings}), 30)
        self.assertEqual(
            sum(
                r["node"] == "i10-n34119" and r["block"] == "b2e10813dc4f2518755a0"
                for r in crossings
            ),
            5,
        )
