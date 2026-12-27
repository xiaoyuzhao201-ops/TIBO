"""Checks on the public G24 research tables and adversarial examples."""

import json
import unittest
from itertools import combinations

from tibo.benchmark import (
    ARCHIVE,
    Clades,
    adjudicate,
    aggregate,
    bits,
    combine,
    find,
    group_key,
    verdict,
)
from tibo.systematics import rows


class Projection(unittest.TestCase):
    def test_all_rooted_intersections(self):
        toy = Clades(
            [
                ("root", -1, 0),
                ("a", 0, 0),
                ("b", 0, 0),
                ("c", 1, 0),
                ("d", 1, 3),
                ("e", 2, 4),
                ("f", 2, 5),
                ("g", 3, 1),
                ("h", 3, 2),
            ]
        )
        leaves = set(range(1, 6))
        groups = {"a": {1, 2, 3}, "b": {4, 5}, "c": {1, 2}}
        for n in range(2, 5):
            for sub in combinations(leaves, n):
                g = set(sub)
                same, opponents = toy.rivals(sum(1 << (x - 1) for x in g))
                self.assertEqual(same, next((k for k, y in groups.items() if y == g), ""))
                observed = {k: tuple(set(bits(s)) for s in arms) for k, arms in opponents}
                expected = {
                    k: (g & y, g - y, y - g, leaves - g - y)
                    for k, y in groups.items()
                    if g & y and g - y and y - g
                }
                self.assertEqual(observed, expected)
        self.assertEqual(group_key((0b101, 0b10, 0b1000, 0))[1], ["1,3", "2", "4"])

    def test_root_conflict_without_exterior(self):
        toy = Clades([("root", -1, 0), ("a", 0, 0), ("3", 0, 3), ("1", 1, 1), ("2", 1, 2)])
        self.assertEqual(toy.rivals(0b101), ("", [("a", (1, 4, 2, 0))]))
        self.assertEqual(combine("unavailable", "supports"), "unavailable")
        self.assertEqual(combine("supports", "unavailable"), "unavailable")
        self.assertEqual(aggregate([]), "unavailable")
        self.assertEqual(verdict("xz", "single"), "insufficient")
        self.assertEqual(combine("counter", "unavailable"), "counter")
        self.assertEqual(aggregate(["insufficient", "counter", "unavailable"]), "counter")
        self.assertEqual(aggregate(["supports", "unavailable"]), "unavailable")
        self.assertEqual(verdict("xz", "yz"), "counter")
        self.assertEqual(verdict("mixed"), "unresolved")

    def test_invalid_trees(self):
        for tree in [
            [("a", -1, 1), ("a", 0, 2)],
            [("a", -1, 0), ("b", 0, 1), ("c", 0, 1)],
            [("r", -1, 0), ("a", -1, 2)],
            [("a", -1, 0), ("b", 0, 1)],
        ]:
            with self.assertRaises(ValueError):
                Clades(tree)

    def test_working_without_resolution(self):
        old = {"working": "1", "challenged": "1", "node": "sample", "id": "group", "crossed": "0"}
        case = {"status": "crossed", "rivals": "1", "shared": ""}
        t = {
            "main": "unavailable",
            "full_verdict": "supports",
            "paired_verdict": "unavailable",
            "runs": "",
            "raw": "unavailable",
            "raw_mask": "unavailable",
            "first": "unavailable",
            "second": "unavailable",
        }
        d = adjudicate(old, case, [t], None)
        self.assertEqual((d["working"], d["strict"], d["reason"]), (1, 0, "projection_gap"))
        t.update(main="counter", full_verdict="counter")
        d = adjudicate(old, case, [t], None)
        self.assertEqual((d["working"], d["strict"]), (0, 0))
        d = adjudicate(old, dict(case, status="shared", rivals="0", shared="orig"), [], None)
        self.assertEqual((d["working"], d["strict"], d["main"]), (1, 1, "not_tested"))


class Edition(unittest.TestCase):
    def test_release(self):
        result = ARCHIVE / "results"
        d = list(rows(result / "decisions.tsv.gz"))
        self.assertEqual(len(d), 20473)
        self.assertEqual(sum(r["working"] == "1" for r in d), 11805)
        self.assertEqual(sum(r["strict"] == "1" for r in d), 2800)
        self.assertTrue(all(r["strict"] <= r["working"] <= r["g23_working"] for r in d))
        self.assertTrue(all(r["strict"] <= r["g23_strict"] for r in d))
        self.assertEqual(len({r["node"] for r in d if r["reason"] == "kew_challenge_counter"}), 44)
        strict = {
            r["node"]
            for r in d
            if r["kew"] == "crossed" and r["strict"] == "1" and r["g11_pass"] == r["halves"] == "1"
        }
        self.assertEqual(strict, {"i10-n06073", "i10-n12370", "i10-n14780", "i10-n29304"})
        summary = json.loads((result / "summary.json").read_text())
        self.assertEqual(
            summary["by_candidate"], {"supports": 11, "counter": 65, "unavailable": 101, "open": 8}
        )

    def test_frozen_examples(self):
        item = find(ARCHIVE, "i10-n17127")
        self.assertEqual(item["decisions"][0]["reason"], "projection_gap")
        self.assertEqual(len(item["projections"]), 60)
        accepted = find(ARCHIVE, "i10-n14108")
        self.assertEqual(accepted["decisions"][0]["strict"], "1")
        self.assertEqual(accepted["decisions"][0]["g11"], "")
        self.assertEqual(len(accepted["rivals"]), 2)
        hit = find(ARCHIVE, "k4-n31641")
        self.assertIn("i10-n29305", {r["node"] for r in hit["decisions"]})
        with self.assertRaises(ValueError):
            find(ARCHIVE, "missing")


if __name__ == "__main__":
    unittest.main()
