import unittest
from collections import Counter

from tibo.benchmark import deliver
from tibo.native_five import HOME, assemble
from tibo.systematics import rows


class NativeFiveTests(unittest.TestCase):
    def test_original_and_missing(self):
        deliver(HOME / "results", assemble(), True)
        cases = list(rows(HOME / "results/profiles.tsv"))
        self.assertEqual(
            Counter(r["window"] for r in cases if r["available"] == "1"),
            {"native": 52, "loci": 48, "paired": 48},
        )
        self.assertEqual(
            {r["node"] for r in cases if r["available"] == "0"}, {"i10-n00496"}
        )
        original = [r for r in cases if r["window"] == "native" and r["inner"] == "1"]
        self.assertEqual(len(original), 20)
        self.assertEqual(sum(int(r["marginal"]) for r in original), 16)
        self.assertEqual(
            {r["node"] for r in original if r["marginal"] == "0"}, {"i10-n00496"}
        )
        self.assertEqual({r["joint"] for r in cases}, {""})

    def test_defer_asymmetry(self):
        cases = list(rows(HOME / "results/summary.tsv"))
        self.assertEqual(len(cases), 162)
        for r in cases:
            if r["test"] == "joined":
                self.assertEqual(int(r["direct_left"]), int(r["window"] != "native"))
                expect = (
                    int(r["original"]) - int(r["changed"])
                    if r["defer"] == "out"
                    else 0
                    if r["window"] == "native"
                    else 3
                )
                self.assertEqual(int(r["remaining"]), expect)
