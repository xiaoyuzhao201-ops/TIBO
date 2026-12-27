"""Enumerate internal assignments and binary resolutions independently on synthetic examples."""

import json
import unittest
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

from tibo.character import RATES, best4, four, frontiers, optimum, regimes, scores

DATA = json.loads((Path(__file__).parent / "fixtures/habitat29.json").read_text())


def frozen(t):
    return tuple(map(frozen, t)) if isinstance(t, list) else t


@cache
def resolutions(t):
    if not isinstance(t, tuple):
        return (t,)
    if len(t) == 1:
        return tuple((s,) for s in resolutions(t[0]))
    out = []
    for mask in range(1, 2 ** len(t) - 1, 2):
        groups = [tuple(x for i, x in enumerate(t) if (mask >> i) & 1 == side) for side in (0, 1)]
        options = [resolutions(q[0] if len(q) == 1 else q) for q in groups]
        out.extend(product(*options))
    return tuple(out)


def labelings(t, n):
    choices = []
    edges = []

    def visit(v, parent):
        i = len(choices)
        if parent is not None:
            edges.append((parent, i))
        choices.append(range(n) if v is None or isinstance(v, tuple) else [v])
        if isinstance(v, tuple):
            for c in v:
                visit(c, i)

    visit(t, None)
    for states in product(*choices):
        yield states[0], tuple((states[i], states[j]) for i, j in edges)


def all_binary(t):
    return {(p, edges.count((0, 1)), edges.count((1, 0))) for p, edges in labelings(t, 2)}


def minimum(allowed, cost, root):
    values = [(cost(x), x) for x in allowed if root == "free" or x[0] == int(root)]
    score = min(q for q, _ in values)
    return score, tuple(sorted({x for q, x in values if q == score}))


class Character(unittest.TestCase):
    def binary_case(self, t):
        direct = all_binary(t)
        soft = [all_binary(h) for h in resolutions(t)]
        for root in ("0", "1", "free"):
            for mode, raw in ((False, direct), (True, set.union(*soft))):
                front = frontiers(t, mode)
                for ratio, (x, y) in RATES.items():
                    self.assertEqual(
                        optimum(front, root, ratio),
                        minimum(raw, lambda v, x=x, y=y: x * v[1] + y * v[2], root),
                    )
                intervals = regimes(front, root)
                points = {Fraction(b) for r, i, j, a, b in intervals if b != "inf"}
                for x in {Fraction(1, 9), Fraction(1), Fraction(2), Fraction(33)} | points:
                    winners = {
                        (r, i, j)
                        for r, i, j, a, b in intervals
                        if Fraction(a) <= x and (b == "inf" or x <= Fraction(b))
                    }
                    self.assertEqual(
                        winners, set(minimum(raw, lambda v, x=x: x * v[1] + v[2], root)[1])
                    )
            self.assertEqual(
                set(scores(t, root)), {minimum(s, lambda v: v[1] + v[2], root)[0] for s in soft}
            )

    def test_synthetic_trees(self):
        for t in DATA["binary"]:
            with self.subTest(tree=t):
                self.binary_case(frozen(t))

    def test_every_small_star(self):
        from itertools import combinations_with_replacement

        for size in range(2, 6):
            for trees in combinations_with_replacement((0, 1, None), size):
                self.binary_case(trees)

    def test_real_root_and_missing(self):
        self.assertEqual(scores((1, 1), "0"), (2,))
        self.assertEqual(scores(((1, 1),), "0"), (1,))
        self.assertEqual(scores((1, 1, None), "0"), (1, 2))
        self.assertEqual(optimum(frontiers((1, 1, None), True))[0], 1)
        self.assertEqual(scores(tuple([0] * 130 + [1] * 135 + [None] * 10), "1"), tuple(range(1, 131)))

    def test_breakpoint_only(self):
        front = (((1, 5), (2, 3), (3, 1), (4, 0)), ())
        self.assertIn((0, 2, 3, "2", "2"), regimes(front, "0"))

    def test_four_states(self):
        for t in DATA["forms"]:
            for ordered in (True, False):
                terms = set()
                for p, edges in labelings(frozen(t), 4):
                    cost = sum(abs(i - j) if ordered else i != j for i, j in edges)
                    record = (
                        p,
                        *(edges.count((i, 3)) for i in range(3)),
                        sum(i == 3 and j != 3 for i, j in edges),
                    )
                    terms.add((cost, record))
                profile = four(frozen(t), ordered)
                for root in ("0", "1", "free"):
                    allowed = [v for v in terms if root == "free" or v[1][0] == int(root)]
                    score = min(c for c, _ in allowed)
                    self.assertEqual(
                        best4(profile, root),
                        (score, tuple(sorted(x for c, x in allowed if c == score))),
                    )

    def test_invalid_leaf(self):
        for t in [(), (0, 8), (False, None), ("unknown", 1)]:
            with self.assertRaises(ValueError):
                frontiers(t)
        with self.assertRaises(ValueError):
            four((0, -1))


if __name__ == "__main__":
    unittest.main()
