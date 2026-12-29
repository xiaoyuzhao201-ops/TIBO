import unittest
from collections import Counter
from fractions import Fraction

from tibo.benchmark import deliver
from tibo.legacy_weight import HOME, assemble
from tibo.systematics import rows


class WeightTests(unittest.TestCase):
    def test_cumulative_replay(self):
        tables = assemble()
        deliver(HOME / "results", tables, True)
        calls = Counter(
            (r["leaf_K"] == r["leaf_Z"] == "C", r["K"] == r["Z"] == "C")
            for r in tables["profiles"]
            if r["n"]
        )
        self.assertEqual(
            calls,
            {
                (True, True): 1186,
                (False, True): 35,
                (True, False): 48,
                (False, False): 219,
            },
        )
        summary = list(rows(HOME / "results/summary.tsv"))
        self.assertEqual(sum(int(r["all_n"]) for r in summary), 5142)
        self.assertTrue(
            all(
                r["eligible"] == r["all_n"]
                and r["first_C"] == r["stable_C"]
                and r["lost_after_C"] == "0"
                for r in summary
            )
        )

    def test_position_and_mean(self):
        calls = Counter(
            r["window"]
            for r in rows(HOME / "results/positions.tsv")
            if r["version"] == "2.1" and r["K"] == r["Z"] == "C"
        )
        self.assertEqual(calls, {"leaf": 48, "equal": 48, "second": 2, "farthest": 48})
        changes = list(rows(HOME / "results/differences.tsv"))
        self.assertEqual(
            Counter(r["window"] for r in changes if Fraction(r["minimum"]) > 0),
            {"farthest": 112, "second": 50},
        )
        self.assertTrue(
            all(
                -1 <= Fraction(r["minimum"]) <= Fraction(r["mean"]) <= 1
                for r in changes
            )
        )
        self.assertEqual(
            Fraction(
                next(
                    r["mean"]
                    for r in changes
                    if r["record"] == "tbm000017"
                    and r["version"] == "1.1"
                    and r["panel"] == "z24-contracted"
                    and r["window"] == "second"
                    and r["source"] == "K"
                )
            ),
            Fraction(5, 572),
        )
