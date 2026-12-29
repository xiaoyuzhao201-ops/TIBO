"""Synthetic identifiers, synthetic tree restrictions and independent checks of the registered rows."""

import json
import unittest

from study.g59.independent.check import direction, paths
from study.g59.independent.check import grade as independent
from tibo import ROOT
from tibo.historical import query, verify
from tibo.historical_counts import call, projection
from tibo.historical_results import breakdown, grade

F = json.loads((ROOT / "tests/fixtures/g59/micro.json").read_text())


class HistoricalTests(unittest.TestCase):
    def test_raw_trees(self):
        for raw, want in F["tests"]:
            data = raw.encode()
            tree, info, n = projection(
                data, F["codes"], {s: (i, "") for s, i in F["codes"].items()}
            )
            self.assertEqual(call(tree, 101, 48), want)
            dist = paths(data, set(F["codes"]))
            self.assertEqual(direction(dist, *F["codes"]), want)

    def test_proportions(self):
        for stop in range(len(F["votes"]) + 1):
            codes = F["votes"][:stop]
            entries = [(j, str(j), tuple(s.count(k) for k in "ABCU")) for j, s in enumerate(codes)]
            details = grade(entries)[1][0]
            result, shares = independent(codes)
            self.assertEqual(details["vote"], result)
            for k, v in shares.items():
                self.assertEqual(details[k], v)
        self.assertEqual(
            breakdown(F["transfers"]),
            dict(observed=8, different=6, mixed_with_U=2, changed_twice=5, cancel=3),
        )

    def test_replay(self):
        self.assertEqual(verify()["counts"]["rows"]["ledger"], 1416)
        sample = query()
        self.assertEqual([x["n"] for x in sample["grades"]], ["37"] * 3)
        self.assertEqual(
            [x["mean_C"] for x in sample["details"] if x["part"] == "all"], ["143/148"] * 3
        )
        self.assertEqual(sum(int(x["count"]) for x in sample["joint"] if x["part"] == "all"), 135)
        self.assertTrue(all(x["vote"] == "missing" for x in query(drop=41)["grades"]))
        self.assertEqual(
            [x["reason"] for x in query(identifier="ERR2109151")["deleted"]],
            ["Overrepresented_genus", "Other"],
        )
        self.assertEqual(
            sum(
                r["x2"] != r["x3"]
                for r in query(locus="6498")["ledger"]
                if r["x2"] in "ABCU" and r["x3"] in "ABCU"
            ),
            2,
        )
        with self.assertRaises(ValueError):
            query(drop=49)
        with self.assertRaises(ValueError):
            query(locus="x")
