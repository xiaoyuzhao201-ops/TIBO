import unittest
from collections import Counter
from fractions import Fraction

from tibo.benchmark import deliver
from tibo.legacy_five import assemble
from tibo.legacy_five_counts import HOME, possibilities
from tibo.systematics import rows, tsv


class FiveTests(unittest.TestCase):
    def test_topologies(self):
        items = list(possibilities())
        self.assertEqual(tsv(items), (HOME / "counts/trees.tsv").read_text())
        self.assertEqual((len(items), len({r["triple"] for r in items})), (26, 23))
        self.assertEqual(
            {
                r["triple"]: r["cherries"]
                for r in items
                if r["triple"] in ("BCC", "CCC")
            },
            {"BCC": "Rc,ed", "CCC": "Lc,ed"},
        )

    def test_paired(self):
        deliver(HOME / "results", assemble(), True)
        refs = list(rows(HOME / "results/profiles.tsv"))
        self.assertEqual(len(refs), 288)
        self.assertEqual(
            sum(
                int(r["quintets"])
                for r in refs
                if r["window"] == "full" and r["source"] == "K"
            ),
            20989774,
        )
        self.assertEqual({r["joint"] for r in refs}, {""})
        positive = [
            r for r in refs if r["I"] in ("B", "C") and r["left"] == r["right"] == "C"
        ]
        self.assertEqual(
            Counter((r["window"], r["source"]) for r in positive),
            {("full", "Z"): 8, ("farthest", "Z"): 8},
        )
        for r in positive:
            self.assertGreater(int(r[r["I"] + "CC"]), 0)
            if r["window"] == "full":
                parts = {
                    a["half"]: Fraction(a["minimum"])
                    for a in rows(HOME / "independent/withdrawals.tsv")
                    if a["triple"] == r["I"] + "CC"
                    and all(
                        a[k] == r[k]
                        for k in ("node", "panel", "record", "window", "source")
                    )
                }
                self.assertGreater(min(parts["all"], parts["0"]), Fraction(1, 2))
                self.assertLess(parts["1"], Fraction(1, 2))
                self.assertEqual(parts["1"], Fraction(r["joint_" + r["I"] + "CC"]))
