"""Tests on archived research results and generic source aggregation."""

import unittest
from collections import Counter

from tibo.joint_withdrawal import inputs, source_mask


class StudyReference(unittest.TestCase):
    def test_suppliers(self):
        self.assertEqual(source_mask((2, 1, 0)), 3)
        self.assertEqual(source_mask((1, 1, 0)), 3)
        self.assertEqual(source_mask((0, 1, 0)), 2)
        with self.assertRaises(ValueError):
            source_mask((1, -1, 0))

    def test_universe(self):
        anchors = list(inputs(66, "anchors.tsv.gz"))
        self.assertEqual(len({r["anchor"] for r in anchors}), 20475)
        counts = Counter()
        for r in inputs(66, "cohorts.tsv.gz"):
            key = r["layer"], r["mask"]
            counts[key] += int(r["count"])
            if int(r["index"]):
                self.assertEqual(int(r["count"]), len(r["anchors"].split(",")))
            else:
                self.assertEqual(r["anchors"], "")
        self.assertEqual(len(counts), 16)
        self.assertEqual(set(counts.values()), {20475})

    def test_cross_check(self):
        groups = list(inputs(66, "groups.tsv"))
        rows = {
            (r["layer"], r["node"], r["mask"]): r for r in inputs(66, "members.tsv.gz")
        }
        self.assertEqual(len(rows), 561 * 8)
        examples = {(r["layer"], r["node"]) for r in inputs(66, "interactions.tsv")}
        for r in groups:
            vals = [rows[r["layer"], r["node"], m] for m in "3567"]
            passed = all(int(v["zero_same"]) for v in vals) and not any(
                int(vals[-1][k]) for k in ("lost", "changed")
            )
            self.assertEqual(passed, bool(int(r["separate"])))
            joint = passed and not any(int(v["lost"]) + int(v["changed"]) for v in vals)
            self.assertEqual(joint, bool(int(r["joint"])))
            if passed:
                self.assertIn((r["layer"], r["node"]), examples)
                self.assertEqual([int(v["lost"]) for v in vals], [0, 0, 1, 0])
                self.assertEqual(vals[2]["failed_hard_feasible"], "1")
        self.assertEqual(len(examples), 3)
        self.assertFalse(list(inputs(66, "replaced.tsv")))

    def test_witnesses(self):
        states = list(inputs(66, "states.tsv.gz", "witness"))
        self.assertEqual(len(states), 12)
        for r in states:
            primary = r["mask"] == "6" and r["omit"] == "1"
            self.assertEqual(primary, int(r["ways"]) > 1)
            self.assertEqual(primary, r["low"] != r["high"])
            if primary or r["layer"] == "strict":
                self.assertEqual(r["conflicts"], "0")
        for r in inputs(66, "votes.tsv.gz", "witness"):
            if r["retained"] == "1":
                self.assertEqual((r["after_n"], r["after"]), ("0", "missing"))
