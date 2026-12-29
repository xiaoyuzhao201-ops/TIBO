"""G45 independent Gray traversal vs literal contraction and explicit state enumeration."""

import json
import unittest
from itertools import product

from study.g45.independent.check import run
from study.g45.independent.gray import (
    COSTS,
    ROOTS,
    certificates,
    enumerate_profiles,
    optima,
)
from tibo import ROOT

CASES = json.loads((ROOT / "tests/fixtures/g45_independent/trees.json").read_text())


def explicit(t, m):
    # Delete every absent vertex, and connect children to its actual parent.
    parent = {u: p for p, children in t["children"].items() for u in children}
    for j, v in enumerate(t["optional"]):
        if not m & (1 << j):
            anc = parent.pop(v)
            parent = {u: anc if p == v else p for u, p in parent.items()}
    unknown = sorted((parent.keys() | {t["root"]}) - t["labels"].keys())
    possible = set()
    for states in product((0, 1), repeat=len(unknown)):
        values = {**t["labels"], **dict(zip(unknown, states, strict=True))}
        gains = sum(values[x] < values[y] for y, x in parent.items())
        losses = sum(values[x] > values[y] for y, x in parent.items())
        possible.add((values[t["root"]], gains, losses))
    return possible


def minimal_members(members):
    return sorted(x for x in members if not any(y != x and y & x == y for y in members))


class IndependentTests(unittest.TestCase):
    def test_contraction_and_all_ties(self):
        seen = set()
        for t in CASES:
            records = enumerate_profiles(**t)
            self.assertEqual(len(records), 1 << len(t["optional"]))
            for mask, both in enumerate(records):
                vectors = explicit(t, mask)
                for root, allowed in ROOTS.items():
                    for cost, (a, b) in COSTS.items():
                        table = {v: a * v[1] + b * v[2] for v in vectors if v[0] in allowed}
                        best = min(table.values())
                        expected = tuple(sorted(v for v, s in table.items() if s == best))
                        self.assertEqual(optima(both, root, cost), (best, expected))
                        seen.add(len(expected))
        self.assertIn(1, seen)
        self.assertTrue(any(i > 1 for i in seen))

    def test_nonmonotone_certificates(self):
        # All Boolean predicates on three branches for which the full tree passes.
        for prefix in product((False, True), repeat=7):
            flags = (*prefix, True)
            valid = {m for m in range(8) if flags[m]}
            failed = {7 ^ m for m in range(8) if not flags[m]}
            stable = {m for m in range(8) if all(flags[m | extra] for extra in range(8))}
            self.assertEqual(
                certificates(flags),
                {
                    "obtain": minimal_members(valid),
                    "lose": minimal_members(failed),
                    "retain": minimal_members(stable),
                },
            )

    def test_reject_invalid_measurements(self):
        t = CASES[0]
        for edit in (
            {"root": "A"},
            {"optional": ["A", "A"]},
            {"optional": ["u"]},
            {"labels": {"w": 2}},
            {"labels": {"r": 1}},
        ):
            with self.assertRaises(ValueError):
                enumerate_profiles(**(t | edit))
        with self.assertRaises(ValueError):
            certificates([True, False])

    def test_archived_summary_and_topology(self):
        run()
