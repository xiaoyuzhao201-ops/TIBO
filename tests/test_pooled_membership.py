import unittest
from collections import Counter
from fractions import Fraction
from itertools import combinations

from tibo.pooled_membership import HOME
from tibo.systematics import rows

DATA = HOME / "results"


class PooledMembershipTests(unittest.TestCase):
    def test_union(self):
        plans = {r["plan"]: r for r in rows(DATA / "plans.tsv")}
        self.assertEqual(len(plans), 96)
        self.assertEqual(len({r["choices"] for r in plans.values()}), 96)
        self.assertEqual(len({r["assignments"] for r in plans.values()}), 64)
        self.assertEqual(
            {frozenset(p) for p in combinations(plans, 2)},
            {
                frozenset((r["plan"], r["other"]))
                for r in rows(DATA / "separation.tsv.gz")
            },
        )
        total = {r["family"]: int(r["assignments"]) for r in rows(DATA / "summary.tsv")}
        self.assertEqual(total["pooled"], total["each"] + total["other"])
        self.assertEqual(
            total["pooled"], sum(int(p["assignments"]) for p in plans.values())
        )
        self.assertEqual(
            total["each"],
            sum(int(p["assignments"]) for p in plans.values() if p["six"]),
        )
        self.assertEqual(
            {i for i, p in plans.items() if p["rank"] == "95"}, {"92", "93"}
        )

    def test_neighbors(self):
        ratios = Counter()
        for r in rows(DATA / "comparisons.tsv.gz"):
            ratios[
                int(r["index"]), Fraction(int(r["count_in"]), int(r["count_out"]))
            ] += 1
        self.assertEqual(len(ratios), 7)
        self.assertEqual(ratios[0, Fraction(9, 5)], 48)
        self.assertEqual(sum(ratios.values()), 304)
        self.assertEqual({i for i, q in ratios if q > 1}, {0})
        self.assertEqual({i for (i, _), n in ratios.items() if n == 32}, {5, 6})
