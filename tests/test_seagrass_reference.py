"""G58. Small enumerations with missing arms and different versions of the same leaves."""

import json
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

from tibo.quartet_rows import direction, distances, integers
from tibo.seagrass_reference import audit_sources, stages
from tibo.seagrass_reference_byqm import PAIRS, VOTES, cell, regions
from tibo.seagrass_reference_counts import (
    AFTER,
    BEFORE,
    COUNTS,
    Request,
    compile_worker,
    count,
)
from tibo.seagrass_reference_input import HOME
from tibo.systematics import rows

FIXTURE = Path(__file__).parent / "fixtures/g58/trees.json"
TREES = json.loads(FIXTURE.read_text())
PAIRED = ((2, 12, 1), (3, 13, 1), (4, 14, 2), (5, 15, 2), (6, 16, 3), (7, 17, 4))


def enumerate_votes(matrix, q, subset, offset):
    l, r, c, d = ({pair[offset] for pair in PAIRED if pair[2] == j} & subset for j in range(1, 5))
    e = {1 + 10 * offset} & subset
    arms = (l, r, e, c) if q == "I" else (e, l | r, c, d)
    votes = [0] * 4
    for quadruple in product(*arms):
        votes[direction(matrix, *quadruple)] += 1
    return tuple(map(len, arms)) + tuple(votes)


class Seagrass(unittest.TestCase):
    def test_each_leaf_and_paired_arms(self):
        tests = []
        for i, j, k in (*PAIRED, (0, 0, 0)):
            for q in ("I", "O"):
                tests.append(Request(str(i), "n", "u", q, "-LRCD"[k], (1, 11), (i, j), PAIRED))
        panels = ("first", "second")
        source = [[(str(i), raw.encode()) for raw in pair] for i, pair in enumerate(TREES)]
        with tempfile.TemporaryDirectory() as folder:
            exe = Path(folder) / "check"
            compile_worker(exe)
            own, common = count(exe, tests, source, panels, len(TREES))
        for pos, pair in enumerate(source):
            matrices = [distances(integers(raw)) for _, raw in pair]
            for h, matrix in enumerate(matrices):
                local = set(matrix)
                intersection = {t for t in local if t + 10 - 20 * h in matrices[1 - h]}
                for test in tests:
                    t = test.t[h]
                    for table, subset in ((own, local), (common, intersection)):
                        row = table[test.tag(panels[h])][pos]
                        self.assertEqual(row["present"], int(t in subset))
                        for fields, visible in ((BEFORE, subset), (AFTER, subset - {t})):
                            self.assertEqual(
                                tuple(row[k] for k in fields),
                                enumerate_votes(matrix, test.q, visible, h),
                            )

    def test_same_tree_transfer(self):
        totals = Counter()
        for raw, _ in TREES:
            tree = integers(raw.encode())
            summary = cell(tree, {4, 5, 7}, {6}, 1, 2, 3)
            matrix = distances(tree)
            expected = Counter()
            for r in (4, 5, 7):
                if {1, 2, 3, 6, r} <= matrix.keys():
                    a, b = (VOTES[direction(matrix, s, r, 1, 6)] for s in (2, 3))
                    expected[a + b] += 1
            self.assertEqual({k: summary[k] for k in PAIRS}, {k: expected[k] for k in PAIRS})
            totals.update(expected)
        self.assertTrue(totals["UU"] and any(k[0] != k[1] for k in totals))

    def test_unmeasured_is_distinct_from_stable(self):
        windows, changes = stages(
            [
                (0, "x", (1, 2, 3, 4), (0, 0, 0, 0)),
                (1, "y", (2, 4, 0, 2), (1, 2, 0, 1)),
                (5, "z", (0, 0, 1, 1), (0, 0, 1, 0)),
            ]
        )
        self.assertEqual(list(map(len, windows)), [3, 2, 2])
        self.assertEqual(changes, [0, 0, 1, 1])
        self.assertEqual([r[0] for r in windows[1]], [1, 5])

    def test_identity_and_endpoints(self):
        self.assertEqual([len(v) for v in regions()], [10, 3])
        data = audit_sources()
        self.assertEqual(sum(r["role"] == "e" and r["k3_status"] == "run" for r in data), 1)
        self.assertEqual(sum(r["k3_status"] == "code" for r in data), 1)
        self.assertEqual(len(list(rows(COUNTS / "origins.tsv.gz"))), 13)
        checks = list(rows(COUNTS / "chains.tsv.gz"))
        self.assertEqual([r["direct"] for r in checks], ["1"] * 5)
        grades = list(rows(HOME / "results/profiles.tsv.gz"))
        self.assertEqual(len(grades), 84 * 3)
        self.assertTrue(all(r["vote"] == "missing" for r in grades if r["stage"] != "before"))
        self.assertEqual(
            [r["n"] for r in grades if r["scope"] == "paired" and r["stage"] == "before"],
            ["153", "153", "154", "154"],
        )
