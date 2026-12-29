"""Compare e-rooted sectors to four-point distances before and after changing visibility."""

import json
import unittest
from fractions import Fraction
from itertools import product

from study.g63.independent.check import TARGET, Graph
from tibo import ROOT
from tibo.eminium_contrasts import decomposition
from tibo.eminium_old import masks
from tibo.eminium_outside import split
from tibo.eminium_trace import directions, histogram, query
from tibo.quartet_rows import integers

F = json.loads((ROOT / "tests/fixtures/g63/arms.json").read_text())


class EminiumTests(unittest.TestCase):
    def test_sector_margins_and_joint_traces(self):
        x, c, d = (set(F[k]) for k in ("inside", "sister", "outer"))
        mapping = {str(i).encode(): i for i in x | c | d}
        mapping[str(F["focus"]).encode()] = TARGET
        test = []
        for raw in F["trees"]:
            tree = integers(raw.encode(), mapping)
            parts = masks(tree, x, c, d, TARGET)
            graph = Graph(raw.encode(), mapping, False, x | c)
            for a, b in sorted(parts):
                values = graph.calls(a, b, sorted(d))
                self.assertEqual(
                    parts[a, b],
                    tuple(
                        sum(1 << j for j, k in zip(sorted(d), values, strict=True) if k == v)
                        for v in range(4)
                    ),
                )
            test.append((parts, graph))
        for (u, g), (v, h) in product(test, repeat=2):
            pairs = tuple(sorted(u))
            groups = split(d, [q for p in pairs for q in (u[p], v[p])])
            sets = [(pairs, name, ids) for name, ids in groups.items()]
            a, *others = F["removed"]
            keep = d - set(others)
            calls = directions(sets, keep, a)
            observed = histogram(calls)
            expected = [0] * 16
            for l, r in pairs:
                if a in (l, r):
                    continue
                for i, j in zip(g.calls(l, r, keep), h.calls(l, r, keep), strict=True):
                    expected[4 * i + j] += 1
            self.assertEqual(observed, tuple(expected))

    def test_fraction_difference(self):
        for item in F["signals"]:
            self.assertEqual(
                decomposition(item["original"], item["common"], item["reduced"]),
                tuple(item["decomposition"]),
            )
        self.assertEqual(decomposition("", "0", "0"), ("", "", "", 0))

    def test_recovered_signals(self):
        base = query(locus="4724")
        self.assertEqual((base["retained"], base["quartets"]), (97, 2259085))
        self.assertEqual(base["locus"]["nonzero_calls"]["before"]["255/231"], {"AA": 5350})
        self.assertEqual(base["locus"]["nonzero_calls"]["before"]["255/232"], {"AB": 5350})
        self.assertEqual((base["kew"]["unanimous"], base["z24"]["odd"]), ("C", "mixed"))
        alt = query(drop=232, exterior=220, exact=True)
        self.assertTrue(Fraction(alt["z24"]["parts"][2]["min_A"]) > Fraction(1, 2))
        self.assertEqual(alt["retained"], 92)
        self.assertEqual(query(drop=232, restore=("4724",))["z24"]["odd"], "mixed")
        self.assertEqual(query(drop=232, restore=("5554",))["z24"]["odd"], "A")
        with self.assertRaises(ValueError):
            query(drop=232, restore=("6295",))
        with self.assertRaises(ValueError):
            query(exterior=231)
