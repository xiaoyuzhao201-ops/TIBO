from collections import Counter
from fractions import Fraction
from unittest import TestCase

from tibo.marine_joint import (
    HOME,
    ROOT,
    baseline,
    binary,
    coding,
    compare,
    restored,
    tsv,
)
from tibo.marine_joint_local import reload_domains
from tibo.systematics import rows


class MarineJoint(TestCase):
    def test_archive(self):
        domains = dict(reload_domains())
        counts = {name: {} for name in domains}
        for r in rows(HOME / "results/spectrum.tsv"):
            hist = counts[r["profile"]].setdefault((r["measure"], r["root"]), Counter())
            key = int(r["score"]), r["optima"]
            self.assertNotIn(key, hist)
            hist[key] = int(r["count"])
        baseline(counts)
        diffs = list(compare(domains, counts))
        self.assertEqual(tsv(diffs), (HOME / "results/comparisons.tsv").read_text())
        expected = {
            "placements": Fraction(2, 3),
            "pairs": Fraction(103, 115),
            "trees": Fraction(571, 617),
        }
        for row in diffs:
            if row["before"] == "d2":
                self.assertEqual(row["reweighted"], 0)
                self.assertEqual(row["old"], row["new"])
                self.assertEqual(Fraction(row["shared"], row["old"]), expected[row["measure"]])
        self.assertEqual(len(counts["d5"]["trees", "0"]), 41)

    def test_aliases(self):
        records = list(rows(HOME / "results/cases.tsv"))
        self.assertEqual(len(records), 12)
        for r in records:
            if r["layer"] == "working" and r["mask"] == "7":
                self.assertEqual((r["hard_feasible"], r["deferred"]), ("0", "22"))
            if r["mask"] == "6" and r["omit"] == "1":
                self.assertEqual(r["hard_feasible"], "1")
                self.assertGreater(int(r["ways"]), 1)

    def test_key_change(self):
        items = {}
        for r in rows(HOME / "local/spectrum.tsv"):
            if r["measure"] == "trees":
                key = r["treatment"], r["other_blocks"], r["owners"]
                items.setdefault(key, set()).add((r["score"], r["optima"]))
        self.assertEqual(len(items), 16)
        baseline_set = items["native", "d4", "i10-n00114"]
        for (t, tag, p), s in items.items():
            self.assertEqual(
                len(s - baseline_set), 23 if t == "native" and "i10-n00124" in p else 0
            )
            if t == "hide_one":
                self.assertEqual(s, baseline_set)

    def test_real_unknown_restoration(self):
        if not (ROOT / "data/registrations/marine/forward-balanced/coding.tsv").is_file():
            self.skipTest("full source cache absent")
        obs = coding(None)
        domains = dict(reload_domains())
        for label in ("trees", "pairs"):
            s = domains["d4"]
            self.assertEqual(binary(s, obs, label), restored(s, obs, label))
