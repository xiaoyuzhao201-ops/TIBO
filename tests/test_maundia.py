"""Material substitutions, unresolved directions and the named 3.0 public example."""

import itertools
import unittest
from fractions import Fraction

from tibo.exchange_results import rates
from tibo.kew3 import RESULTS, E, S, bridge
from tibo.maundia import query
from tibo.paired_trees import NODES, Q1, Q2, Metric, Regions, marginals, transition
from tibo.quartet_rows import direction, distances
from tibo.systematics import rows


class Exchange(unittest.TestCase):
    def test_all_pair_partition(self):
        for tree in (
            (1, 2, 3, 4, 5),
            ((1, 2), (3, 4), 5),
            ((1, (2, 3, 4)), 5, 6),
            ((1, 2, 3), (4, 5, 6, 7)),
            (((1, 2), (3, 4)), ((5, 6), 7)),
            (1, (2, (3, (4, 5)))),
        ):
            d = distances(tree)
            metric = Metric(tree, d.keys())
            for a, b in itertools.combinations(d, 2):
                self.assertEqual(d[a][b], metric.d[a][b])
                observed = metric.focal_pairs(a, b)
                expected = [
                    direction(d, a, b, c, e) for c, e in itertools.combinations(set(d) - {a, b}, 2)
                ]
                self.assertEqual(
                    (observed["together"], observed["split"], observed["unresolved"]),
                    (expected.count(0), expected.count(1) + expected.count(2), expected.count(3)),
                )

    def test_unresolved_substitution(self):
        d = distances(((1, 3), 2, 4, 5))
        transfers = transition(d, d, Q1, 1, 2, ((3,), (4,), (5,)))
        self.assertEqual(transfers[3], 1)
        self.assertEqual(marginals(transfers), ((1, 0, 0, 0), (0, 0, 0, 1)))
        self.assertEqual(transition(d, d, Q2, 1, 2, ((3,), (4,), ())), [0] * 16)

    def test_region_members(self):
        mapping = bridge()
        self.assertEqual(mapping[S], 43)
        self.assertNotIn(E, mapping)
        self.assertNotIn(2640, mapping)
        plan = Regions()
        self.assertEqual(plan.ordinal(plan.zones["C"]), (37, 38, 41))
        for key in NODES:
            a, b, d = plan.arms(key, plan.reference, True)
            self.assertEqual(set(a + b + d), plan.reference)
            self.assertEqual(len(a + b + d), 7238)
            self.assertFalse(set(a + b + d) & {S, E})

    def test_missing_and_boundary(self):
        self.assertEqual(rates([(0, 0, 0, 0)])["vote"], "missing")
        self.assertEqual(rates([(0, 0, 0, 1)] * 2)["vote"], "undecided")
        borderline = rates([(1, 0, 0, 0)] * 29 + [(0, 1, 0, 0)] * 28)
        self.assertEqual(borderline["vote"], "undecided")
        self.assertEqual(borderline["min_AB"], "1/2")
        with self.assertRaises(ValueError):
            rates([(0, 0, 1, -1)])

    def test_published_contrasts(self):
        for node, expected in zip(NODES, ((44, 3), (48, 1)), strict=True):
            entry = query(node)["status"]
            self.assertEqual((entry["changes"], entry["loci"]), expected)
        a = query(Q1, 5945, (55, 38, 36))
        [r] = a["observations"]
        self.assertEqual([r[k] for k in ("S", "E", "S4")], ["AB", "U", "AB"])
        b = query(Q2, 6366, (47, 55, 37))
        [r] = b["observations"]
        self.assertEqual([r[k] for k in ("S", "E", "S4", "missing4")], ["AB", "AC", "", "3"])
        item = next(r for r in b["matched"] if r["comparison"] == "S3_S4_near")
        self.assertEqual((item["triples"], item["d"]), ("0", "0"))
        self.assertEqual(len(b["all_reference_pairs"]["split_loci"]), 5)
        for wrong in ((47, 36, 38), (55, 38, 43), (55, 38, E)):
            with self.assertRaises(ValueError):
                query(Q1, reference=wrong)
        with self.assertRaises(ValueError):
            query(Q2, locus="unregistered")

    def test_conditioned_loci(self):
        candidate = {
            r["comparison"]: r
            for r in rows(RESULTS / "conditional.tsv")
            if r["node"] == Q1 and r["part"] == "all"
        }
        self.assertEqual(Fraction(candidate["S_E_near"]["from_AB"]), Fraction(2419, 3960))
        shared = candidate["S_E_restricted"]
        self.assertEqual((shared["loci"], shared["triples"], shared["changed"]), ("60", "863", "33"))
        self.assertEqual(shared["from_AB"], shared["to_AB"])
        self.assertEqual(shared["from_AB"], candidate["S3_S4_near"]["from_AB"])
        self.assertTrue(Fraction(shared["mean_change"]) > 0)
        with self.assertRaises(ValueError):
            Metric((1, 2, 3, 2), (1, 2))


if __name__ == "__main__":
    unittest.main()
