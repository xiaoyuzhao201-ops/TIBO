import unittest
from collections import Counter

from tibo.benchmark import deliver
from tibo.early_decisions import source
from tibo.legacy_distance import assemble, assess
from tibo.legacy_distance_counts import HOME, partition
from tibo.systematics import rows, tsv


class DistanceTests(unittest.TestCase):
    def test_partition(self):
        layers = list(partition())
        self.assertEqual(tsv(layers), source(HOME / "counts", "layers.tsv").read_text())
        self.assertEqual([r["size"] for r in layers[:3]], [0, 0, 13])
        self.assertEqual(assess({}, 0)["K"], "no_registration")
        self.assertEqual(assess({}, 13)["K"], "unobserved")

    def test_replay(self):
        tables = assemble()
        deliver(HOME / "results", tables, True)
        history = tables["profiles"]
        self.assertEqual(len(history), 1504)
        self.assertEqual(
            Counter((r["near_K"], r["near_Z"]) for r in history if r["step"] == "1"),
            {
                ("unresolved", "unresolved"): 40,
                ("unresolved", "C"): 8,
                ("no_registration", "no_registration"): 8,
            },
        )
        self.assertEqual(
            sum(r["scope_K"] == r["scope_Z"] == "C" for r in history), 1488
        )
        self.assertEqual(sum(r["near_K"] == r["near_Z"] == "C" for r in history), 1234)
        self.assertTrue(
            all(
                r["first_C"] == r["stable_C"] and r["lost_after_C"] == "0"
                for r in rows(HOME / "results/summary.tsv")
            )
        )
        self.assertEqual(
            {
                r["panel"]: r["near_Z"]
                for r in history
                if r["step"] == "13"
                and r["record"] == "tbm006456"
                and r["node"] == "i10-n08415"
            },
            {
                "z24-loci": "unresolved",
                "z24-contracted": "unresolved",
                "z24-raw": "C",
                "z24-retained": "C",
            },
        )
