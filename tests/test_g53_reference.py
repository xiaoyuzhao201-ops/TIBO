import unittest

from study.g53.decomposition import TARGET, reference
from tibo.early_decisions import source
from tibo.systematics import rows


class G10ReferenceTests(unittest.TestCase):
    def test_complete_old_edge(self):
        expected = reference()
        data = [
            r
            for r in rows(source(TARGET, "cells.tsv.gz"))
            if r["arm"] == "all" and r["external"] == "1"
        ]
        self.assertEqual([int(r["position"]) for r in data], list(range(353)))
        counts = [
            ",".join(r[k] for k in ("a", "b", "c", "d", "ab", "ac", "bc")) for r in data
        ]
        self.assertEqual(";".join(counts), expected["ordered_counts"])
        self.assertTrue(all(r["u"] == "0" for r in data))
        (score,) = (
            r
            for r in rows(source(TARGET, "scores.tsv.gz"))
            if r["arm"] == r["subset"] == "all" and r["external"] == "1"
        )
        self.assertEqual(score["mean_A"], expected["q_ab"])
