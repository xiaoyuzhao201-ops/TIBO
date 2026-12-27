"""G30 cover, tree parsing and exact numerical controls against the public records."""

import unittest
from collections import Counter
from fractions import Fraction

from tibo.quartet_rows import (
    direction,
    distances,
    encode,
    integers,
    parse_published,
    prune,
)
from tibo.sap_test import NODE_IDS, OUTCOMES, RESULTS, Plan, votes
from tibo.sapindaceae import query
from tibo.systematics import rows


class Sapindaceae(unittest.TestCase):
    def test_threshold(self):
        tree, tags, support = parse_published("((a:1e-4,b:-1)9:2,(c,d)10,e)4;")
        self.assertEqual(tags, set("abcde"))
        self.assertEqual(support, [9, 10])
        self.assertEqual(tree[1], 4)
        labels = {s: i for i, s in enumerate("abcd", 1)}
        self.assertEqual(encode(prune(tree, labels)), "((1,2),(3,4));")
        self.assertEqual(encode(prune(tree, labels, 10)), "(1,2,(3,4));")
        self.assertEqual(encode(prune(tree, labels, 11)), "(1,2,3,4);")
        self.assertEqual(encode(prune(tree, {}, 10)), ".")
        with self.assertRaises(ValueError):
            prune(parse_published("(a,(b,c));")[0], labels, 10)
        for bad in ("", "(a,a);", "(,a);", "((a:b,c)4,d);", "(a,b)"):
            with self.assertRaises(ValueError):
                parse_published(bad)

    def test_direction(self):
        for i, t in enumerate((b"((1,2),3,4);", b"(1,(3,(2,4)));", b"((1,4),(2,3));", b"(1,2,3,4);")):
            self.assertEqual(direction(distances(integers(t)), 1, 2, 3, 4), i)
        with self.assertRaises(ValueError):
            distances(integers(b"((1,2),(2,3));"))
        self.assertEqual(encode(integers(b"(7,(8,9));", {b"8": 34})), "34;")

    def test_leave_one(self):
        neither = (0, 0, 0, 0)
        xz = (1, 0, 0, 0)
        unknown = (0, 0, 0, 1)
        self.assertEqual(votes([neither])["direction"], "missing")
        self.assertEqual(votes([neither, xz])["direction"], "single")
        boundary = votes([xz] * 12 + [unknown] * 11)
        self.assertEqual(boundary["xz_low"], "1/2")
        self.assertEqual(boundary["direction"], "mixed")
        self.assertEqual(votes([xz] * 12 + [unknown] * 10)["direction"], "xz")
        self.assertEqual(votes([(1, 0, 0, 0), (0, 5, 0, 0)])["xz"], "1/2")
        self.assertEqual(votes([(1, 0, 0, 0), (0, 0, 0, 1)])["unresolved"], "1/2")

    def test_scope_filter(self):
        p = Plan()
        self.assertEqual((len(p.requests), len(p.primary), len(p.axes)), (48, 4, 18))
        self.assertEqual(p.eligible - p.paired.keys(), {11001, 11002})
        for r in p.requests:
            k = r["id"]
            self.assertEqual(r["eligible"], int(k not in p.extras))
            self.assertEqual(p.axes[k][3] - p.paired.keys(), {11001, 11002} if k in p.extras else set())
        with self.assertRaises(ValueError):
            query(NODE_IDS[0], zone="D114")
        with self.assertRaises(ValueError):
            query(NODE_IDS[0], zone="D", quartet=[10952, 10990, 10942, 11001])
        with self.assertRaises(ValueError):
            query(NODE_IDS[1], quartet=[10964, 10990, 10942, 11045])

    def test_real_case(self):
        [r] = query(NODE_IDS[0], quartet=[10960, 10990, 10945, 11045])["comparisons"]
        q = r["quartet"]["observations"]
        self.assertEqual(q["raw"]["counts"], (12, 2, 1, 8))
        self.assertEqual(q["raw"]["votes"]["xz_low"], "1/2")
        self.assertEqual(q["lt10"], q["raw"])
        self.assertEqual(len(q["raw"]["groups"]["absent"]), 320)
        self.assertEqual(q["z24_paired"]["counts"], (14, 7, 2, 1))
        self.assertEqual(q["z24"]["numbering"], "locus")
        self.assertEqual(q["raw"]["numbering"], "row")

    def test_impact_and_coverage(self):
        self.assertEqual([r["retained"] for r in rows(RESULTS / "impact.tsv")], ["1"] * 4)
        self.assertEqual(
            Counter(r["direction"] for r in rows(RESULTS / "withdrawals.tsv")),
            {"xz": 155, "missing": 6},
        )
        keys = {r["id"] for r in rows(RESULTS / "main.tsv")}
        cases = [r for r in rows(RESULTS / "coverage.tsv") if r["id"] in keys]
        self.assertEqual(len(cases), 8)
        self.assertEqual(Counter(r["native_direction"] for r in cases), {"xz": 6, "mixed": 2})
        for r in cases:
            self.assertEqual((r["matched_direction"], r["matched_usable"]), ("xz", "24"))
            self.assertEqual(r["extra_usable"], "129" if r["source"] == "z24" else "2")
            for c in OUTCOMES:
                self.assertEqual(r["leaves_" + c], "0")
                self.assertEqual(
                    Fraction(r["native_" + c]) - Fraction(r["matched_" + c]), Fraction(r["loci_" + c])
                )


if __name__ == "__main__":
    unittest.main()
