"""Exhaustive binary-node reference cases for the G42 attachment audit."""

import json
import unittest
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from pathlib import Path

from study.g40.constraints.history import Target
from study.g42.independent import compare, positions, scores


def fixture():
    path = Path(__file__).parent / "fixtures/g42_independent/cases.json"
    row = json.loads(path.read_text())
    parent = row["parents"]
    choices = row["choices"]
    ancestors = {None: set()}
    for k, p in parent.items():
        ancestors[k] = ancestors[p] | {k}
    lo, hi, bands = {}, {}, {}
    for k in parent:
        lo[k] = frozenset(
            b for b, opts in choices.items() if all(k in ancestors[p] for p in opts)
        )
        hi[k] = frozenset(
            b for b, opts in choices.items() if any(k in ancestors[p] for p in opts)
        )
        band = hi[k] - lo[k]
        bands[k] = Target(k, k, lo[k], hi[k], ((0, band),), 2 ** len(band), "", "")
    return positions.Shape(
        "fixture",
        "test",
        "test",
        0,
        0,
        tuple(parent),
        parent,
        row["anchors"],
        row["blocks"],
        choices,
        lo,
        hi,
        bands,
    ), row["cases"]


def exhaustive(shape, observations):
    # Directly choose all binary internal states. An unknown terminal can match
    # either parent state at zero cost. All edge costs are strictly positive.
    results = Counter()
    for points in product(*shape.choices.values()):
        placement = dict(zip(shape.choices, points))
        shape.check_assignment(placement)
        leaves = dict(shape.anchors)
        for b, k in placement.items():
            leaves.update(dict.fromkeys(shape.blocks[b], k))
        histories = set()
        for bits in product((0, 1), repeat=len(shape.nodes)):
            state = dict(zip(shape.nodes, bits))
            diffs = [state[k] - state[p] for k, p in shape.parent.items() if p]
            diffs.extend(s - state[leaves[u]] for u, s in observations.items())
            histories.add((bits[0], diffs.count(1), diffs.count(-1)))
        for a, b in ((1, 1), (1, 2), (2, 1)):
            for root in ("0", "1", "free"):
                costs = {
                    v: a * v[1] + b * v[2]
                    for v in histories
                    if root == "free" or root == str(v[0])
                }
                least = min(costs.values())
                shown = "|".join(
                    f"{r},{i},{j}"
                    for (r, i, j), s in sorted(costs.items())
                    if s == least
                )
                results[root, f"{a}:{b}", least, shown] += 1
    return results


class CheckPlacements(unittest.TestCase):
    def test_every_placement_and_internal_state(self):
        shape, cases = fixture()
        for name, obs in cases.items():
            with self.subTest(name=name):
                result, witness, dims, payload = scores.solve(shape, obs)
                measured, unknown, compressed = dims
                self.assertEqual(measured * unknown, shape.total)
                self.assertEqual(result.keys(), witness.keys())
                if not obs:
                    self.assertEqual((result, payload), ({}, None))
                    continue
                self.assertEqual(result, exhaustive(shape, obs))
                if name == "mixed":
                    self.assertEqual(unknown, 2)
                elif name == "fixed_pure":
                    self.assertEqual(
                        compressed, 4
                    )  # Both a and c may attach to the root.
                elif name == "optional_pure":
                    self.assertGreater(compressed, 2)
                elif name == "zero":
                    self.assertEqual(result["0", "1:1", 0, "0,0,0"], shape.total)

    def test_illegal_points(self):
        shape, cases = fixture()
        base = {b: v[0] for b, v in shape.choices.items()}
        with self.assertRaisesRegex(ValueError, "unavailable position"):
            shape.check_assignment({**base, "b": "r"})
        with self.assertRaisesRegex(ValueError, "not all"):
            shape.check_assignment({})
        with self.assertRaisesRegex(ValueError, "unplaced observations"):
            scores.solve(shape, {**cases["mixed"], "nonexistent": 1})

    def test_archived_distributions(self):
        output = StringIO()
        with redirect_stdout(output):
            compare.run(positions.HERE.parents[1])
        self.assertIn("5928 outcomes", output.getvalue())
        self.assertIn("No trait re-scoring", output.getvalue())
