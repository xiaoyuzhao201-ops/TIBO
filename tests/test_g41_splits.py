"""Leaf identities, exact split inclusion, and counts after topology contraction versus pruning."""

import json
import runpy
import unittest
from collections import Counter
from types import SimpleNamespace

from tibo import ROOT
from tibo.systematics import rows

HOME = ROOT / "study/g41/splits"
W = SimpleNamespace(**runpy.run_path(str(HOME / "witness.py")))
CHECK = W.base
S = CHECK.s
CASE = json.loads((ROOT / "tests/fixtures/g39/cases.json").read_text())


class ProjectionTests(unittest.TestCase):
    def test_polytomies_and_unequal_material(self):
        trees = [S.body(t.encode(), 9) for t in CASE["trees"][:5]]
        binary, star = trees[1], trees[4]
        self.assertEqual(S.compare(binary, star, "contract")["status"], "matches")
        self.assertGreater(S.compare(star, binary, "contract")["gained"], 0)
        left, right = trees[2], trees[3]
        self.assertEqual(S.compare(left, right, "contract")["same_leaves"], 0)
        self.assertRaises(ValueError, S.body, CASE["bad_trees"][0].encode(), 9)
        self.assertRaises(ValueError, S.body, CASE["bad_trees"][3].encode(), 9)

    def test_registration_and_restriction(self):
        records = list(rows(HOME / "comparisons.tsv"))
        self.assertEqual(len(records), 3180)
        self.assertEqual(sum(int(r["gained"]) for r in records), 0)
        self.assertTrue(all(r["status"] == "matches" for r in records))
        self.assertTrue(all(int(r["same_leaves"]) for r in records if r["kind"] == "contract"))
        self.assertTrue(all(not int(r["lost"]) for r in records if r["kind"] == "restrict"))
        self.assertEqual(sum(int(r["left_only"]) for r in records if r["kind"] == "both"), 3563)
        self.assertEqual(
            sum(int(r["lost"]) for r in records if r["before"] == "onekp-uncontracted"), 133919
        )
        source = {
            m["panel"]: m
            for m in map(
                json.loads, (ROOT / "study/topologies/sources.jsonl").read_text().splitlines()
            )
        }
        archive = list(map(json.loads, (HOME / "sources.jsonl").read_text().splitlines()))
        self.assertEqual(len(archive), 8)
        self.assertTrue(all(m == source[m["panel"]] for m in archive))

    def test_audited_cell_totals(self):
        stats = json.loads((HOME / "checks.json").read_text())
        total = Counter()
        for q in stats.values():
            for v in q.values():
                total.update(v)
        self.assertEqual(
            (total["rows"], total["same_leaf_rows"], total["same_leaf_measured"]),
            (502529480, 221530328, 65012108),
        )
        self.assertEqual((total["violations"], total["mode_0"]), (0, 0))
        data = list(rows(HOME / "monotonicity.tsv.gz"))
        self.assertEqual(len(data), 6360)
        self.assertTrue(all(int(r["violations"]) == 0 for r in data))
        self.assertTrue(
            all(
                int(r["down_U"]) == 0 and int(r["different_sizes"]) == 0
                for r in data
                if r["mode"] == "1"
            )
        )

    def test_witness_counts_and_denominators(self):
        witnesses = list(rows(HOME / "decreases.tsv"))
        self.assertEqual(
            Counter(r["status"] for r in witnesses),
            {"missing": 129, "equal_fraction": 104, "larger_fraction": 50},
        )
        for r in witnesses:
            before, after, raw, main, removed, gained = (
                int(r[k]) for k in ("before", "after", "raw_U", "main_U", "removed", "gained")
            )
            self.assertGreater(before, after)
            self.assertGreater(raw, main)
            self.assertEqual(raw - main, removed - gained)
            self.assertGreaterEqual(main * before, raw * after)


if __name__ == "__main__":
    unittest.main()
