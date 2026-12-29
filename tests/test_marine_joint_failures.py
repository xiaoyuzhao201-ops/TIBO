from collections import Counter
from fractions import Fraction
from itertools import product
from unittest import TestCase

from tibo.marine_joint_failures import HOME, convolve, local_check, rows


class JointFailures(TestCase):
    def test_saturation(self):
        for a, b in product(range(16), repeat=2):
            possible = {
                min(i + j, 3) for i, j in product(range(4), repeat=2) if a >> i & 1 and b >> j & 1
            }
            self.assertEqual(convolve(a, b), sum(1 << u for u in possible))
        local_check()

    def test_weights(self):
        folder = HOME / "results"
        counts = Counter()
        supports = set()
        keys = ["native", "no_same_name", "direct"]
        for r in rows(folder / "joint.tsv"):
            sets = [set(map(int, r[k].split(","))) for k in keys]
            self.assertEqual(r["fail"], "".join(str(int(2 not in x)) for x in sets))
            counts[r["case"], r["fail"]] += int(r["count"])
            supports.add((r["case"], *(sum(1 << j for j in {min(i, 3) for i in x}) for x in sets)))
        self.assertEqual(
            supports,
            {(r["case"], *(int(r[k]) for k in keys)) for r in rows(folder / "support.tsv")},
        )
        seen = set()
        totals = {}
        separate = {}
        for r in rows(folder / "results.tsv"):
            k = r["case"], r["fail"]
            self.assertNotIn(k, seen)
            seen.add(k)
            self.assertEqual(counts[k], int(r["count"]))
            self.assertEqual(totals.setdefault(k[0], int(r["total"])), int(r["total"]))
            self.assertEqual(separate.setdefault(k[0], int(r["isolated"])), int(r["isolated"]))
            self.assertEqual(Fraction(r["share"]), Fraction(counts[k], totals[k[0]]))
            if k[1] not in ("000", "111"):
                self.assertEqual(counts[k], 0)
        self.assertEqual(len(seen), 24)
        for case, total in totals.items():
            self.assertEqual(total, counts[case, "000"] + counts[case, "111"])
        for hist in totals, separate:
            self.assertEqual((hist["both"] - hist["base"]) * 5, 4 * hist["outside"])
        self.assertEqual(counts["both", "111"] * 5, 4 * separate["outside"])
        self.assertEqual(counts["both", "111"], counts["outside", "111"])
        self.assertEqual(counts["base", "111"], 0)
