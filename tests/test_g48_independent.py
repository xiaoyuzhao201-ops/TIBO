"""G48. Compare fixed-tree reductions with literal assignments on small examples."""

import json
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product

from study.g48.independent.catalog import Layout
from study.g48.independent.compare import run
from study.g48.independent.fixed import at, enumerate_trees, ranges, thresholds
from tibo import ROOT

FIX = json.loads((ROOT / "tests/fixtures/g48_independent/layouts.json").read_text())


def brute(s, positions, observed):
    owners = s.anchors | {u: positions[b] for b, units in s.blocks.items() for u in units}
    feasible = [set(), set()]
    for assignment in product((0, 1), repeat=len(s.parent)):
        state = dict(zip(s.parent, assignment, strict=True))
        pairs = [(state[p], state[k]) for k, p in s.parent.items() if p]
        pairs.extend((state[owners[u]], v) for u, v in observed.items())
        feasible[state[s.root]].add((pairs.count((0, 1)), pairs.count((1, 0))))

    def keep(values):
        return tuple(
            sorted(
                (a, b)
                for a, b in values
                if not any((c, d) != (a, b) and c <= a and d <= b for c, d in values)
            )
        )

    return tuple(keep(v) for v in feasible)


class G48Tests(unittest.TestCase):
    def test_full_enumeration(self):
        s = Layout(**{k: FIX[k] for k in ("parent", "anchors", "blocks", "options")})
        for obs in FIX["labels"]:
            data, examples, size = enumerate_trees(s, obs, "u", FIX["domains"])
            self.assertLessEqual(size, 36)
            expected = {k: Counter() for k in FIX["domains"]}
            for owner in product(*s.options.values()):
                choices = dict(zip(s.options, owner, strict=True))
                result = brute(s, choices, obs)
                for name, selection in FIX["domains"].items():
                    if choices["u"] in selection:
                        expected[name][result] += 1
            self.assertEqual(data, expected)
            for (domain, f), choice in examples.items():
                self.assertIn(choice["u"], FIX["domains"][domain])
                self.assertEqual(brute(s, choice, obs), f)

    def test_point_only_and_tied_roots(self):
        pair = tuple(tuple(map(tuple, FIX[k])) for k in ("front0", "front1"))
        self.assertIn(((0, 2, 2), Fraction(2), Fraction(2)), ranges(pair, "0"))
        self.assertEqual(at(pair, "free", 2), ((0, 1, 4), (0, 2, 2), (0, 3, 0), (1, 2, 2)))
        self.assertEqual(at(pair, "free", Fraction(3, 2)), ((0, 3, 0),))
        self.assertEqual(thresholds({pair: 7}, "0"), ("2", "2"))
        self.assertEqual(thresholds({pair: 7}, "1"), ("", ""))
        with self.assertRaises(ValueError):
            at(pair, "free", 0)

    def test_all_published_classes(self):
        totals = run()
        self.assertEqual(
            totals,
            {
                "frontiers": 28992,
                "discrete": 32940,
                "intervals": 6716,
                "witnesses": [28992, 28992],
                "slices": 26328,
            },
        )
