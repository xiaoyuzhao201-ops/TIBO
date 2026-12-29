import unittest
from collections import Counter
from math import prod

from tibo.benchmark import deliver
from tibo.full_membership import HOME, assemble
from tibo.systematics import rows


class FullMembershipTests(unittest.TestCase):
    def test_exact_replay(self):
        deliver(HOME / "results", assemble(), True)
        stats = {r["mode"]: r for r in rows(HOME / "results/summary.tsv")}
        self.assertEqual(
            {k: len(r["assignments"]) for k, r in stats.items()},
            {"record": 1074, "demand": 1067, "prior": 1070},
        )
        r = stats["record"]
        numerator = 1000000 * int(r["prior_projection"])
        self.assertEqual(numerator // int(r["assignments"]), 782046)
        self.assertTrue(
            all(
                int(x["neutral"]) > int(x["strongest_other"])
                for x in rows(HOME / "results/dominance.tsv")
            )
        )

    def test_parts(self):
        parts = list(rows(HOME / "results/components.tsv.gz"))
        totals = Counter()
        for r in rows(HOME / "results/weights.tsv.gz"):
            totals[r["mode"], r["component"]] += int(r["contribution"])
        for r in parts:
            if r["targets"]:
                self.assertEqual(int(r["total"]), totals[r["mode"], r["component"]])
        for row in rows(HOME / "results/summary.tsv"):
            self.assertEqual(
                prod(int(r["total"]) for r in parts if r["mode"] == row["mode"]),
                int(row["assignments"]),
            )
