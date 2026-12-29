import unittest
from collections import Counter

from tibo.benchmark import deliver
from tibo.conflict_factors import HOME, assemble, rows


class ConflictFactorTests(unittest.TestCase):
    def test_replay(self):
        deliver(HOME / "results", assemble(), True)

    def test_guards(self):
        table = {
            r["requires"]: int(r["assignments"])
            for r in rows(HOME / "results/other.tsv")
        }
        factors = {
            (r["indices"], r["choice"]): int(r["factor"])
            for r in rows(HOME / "results/factors.tsv")
        }
        self.assertEqual(factors["2", "I"], table[""])
        self.assertEqual(factors["2", "O"], 96 * table[""] + sum(table.values()))
        self.assertTrue(all(0 < v < table[""] for n, v in table.items() if n))
        self.assertEqual(
            {c: v for (k, c), v in factors.items() if k == "5,6"},
            {"OO": 7, "OI": 1, "IO": 1},
        )
        owners = list(rows(HOME / "results/positions.tsv.gz"))
        self.assertEqual(
            Counter(r["requires"] for r in owners if r["choice"] and r["requires"]),
            Counter({"i10-n09398": 1, "i10-n09401": 1}),
        )
        self.assertEqual(sum(not r["choice"] for r in owners), 421)
