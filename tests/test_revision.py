"""Single-registration changes, lossless projections, and explicit anti-mixing tests."""

import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from tibo.revision import locate, verify
from tibo.scope_changes import decision_table, inclusion, metrics, use_counts
from tibo.scoped import EXTRA, HOME, STAGES, grouped_matching, index, screening, tab


class ScopeChecks(unittest.TestCase):
    def test_bounds_and_no_substitution(self):
        self.assertEqual(index("1,3,4"), 13)
        for seq in ["1,1", "2,1", "0", "20476", "2,"]:
            self.assertRaises(ValueError, index, seq)
        arms = (1, 2, 4, 8)
        self.assertEqual(inclusion(arms, arms), "")
        self.assertEqual(inclusion(arms, (1, 2, 4, 8 + EXTRA)), "d")
        for invalid in [(1, 2, 4, 16), (1, 2, 4, EXTRA), (2, 1, 4, 8), (1, 2 + EXTRA, 4, 8 + EXTRA)]:
            self.assertRaises(ValueError, inclusion, arms, invalid)

    def test_zero_is_distinct_from_absence(self):
        empty = (2, 0, 3, 2, 0, 0, 0, 0)
        new = (2, 1, 3, 2, 4, 2, 0, 6)
        self.assertEqual(metrics(empty, new, 1), (4, 2, 0, 6))
        self.assertEqual(metrics(empty, empty, 1), (0, 0, 0, 0))
        for next_one in [
            (2, 2, 3, 2, 3, 6, 1, 14),
            (2, 2, 3, 2, 4, 2, 0, 6),
            (2, 3, 3, 2, 8, 4, 0, 24),
        ]:
            self.assertRaises(ValueError, metrics, new, next_one, 1)
        self.assertRaises(ValueError, metrics, new, empty, 1)

    def test_cached_summary(self):
        example = next(tab(HOME / "delta", "panels"))
        raw = {k: v for k, v in example.items() if k not in ("changed_cells", "changed_usable")}
        self.assertEqual(use_counts([example], [raw]), [example])
        for field, value in [("changed_cells", "10001"), ("changed_usable", "-1"), ("old_vote", "?")]:
            self.assertRaises(ValueError, use_counts, [dict(example, **{field: value})], [raw])

    def test_version_cannot_be_substituted(self):
        with TemporaryDirectory() as t, redirect_stdout(StringIO()):
            temp = Path(t)
            (temp / "trials.json").write_text("{}")
            fake = {s: temp for s in STAGES}
            with self.assertRaisesRegex(ValueError, "published version"):
                verify(HOME, fake, fake)

    def test_alignment_and_verdict(self):
        mapping = grouped_matching()
        for policy, n in (("same_unit", 8124), ("literal_runs", 7273), ("overlap", 8180)):
            selected = mapping["nuclear", policy]
            self.assertEqual(len(selected), n)
            self.assertEqual(
                [(r["left"], r["right"]) for r in selected if r["left"] in ("4368", "4369")],
                [("4369", "9468")],
            )
        a = locate("i10-n40169")
        self.assertEqual(a["candidates"], 6)
        self.assertEqual(sum(bool(r["z24_after"]) for r in a["members"]), 2)
        self.assertEqual(a["selection"]["g25"]["strict"], {"before": False, "after": True})
        self.assertFalse(a["nearby"])
        self.assertEqual(a["initial"]["paired_nuclear"], {"before": "absent", "after": "ab"})
        self.assertEqual(len(a["measured_initial"]), 8)
        self.assertEqual({r["new_usable"] for r in a["measured_initial"]}, {"328", "292"})
        self.assertRaises(ValueError, locate, "i10-n00001")
        self.assertRaises(ValueError, locate, "Chimonanthus")

    def test_counter_gate_and_comparison(self):
        target = next(r for r in tab(HOME / "g23/inputs", "candidates") if r["node"] == "i10-n40169")
        self.assertEqual(screening(target)["genetic"], "1")
        self.assertEqual(screening(dict(target, paired_nuclear="ac"))["no_contrary"], "0")
        self.assertEqual(screening(dict(target, paired_nuclear="unseen"))["genetic"], "0")
        self.assertEqual(screening(dict(target, tree_nuclear="conflict"))["genetic"], "1")
        candidates, counts = decision_table(HOME)
        self.assertEqual(len(candidates), 20473)
        self.assertEqual([r["node"] for r in candidates if r["changed"]], ["i10-n40169"])
        self.assertEqual(counts["g25_strict"], 1)
        self.assertNotIn("g25_working", counts)


if __name__ == "__main__":
    unittest.main()
