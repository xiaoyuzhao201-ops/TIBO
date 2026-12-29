"""Exhaustive reference domain with two overlapping band restrictions."""

import json
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

from study.g40.constraints.history import Target, read
from study.g40.constraints.storage import digest
from study.g42.independent.compare import parse
from study.g42.independent.positions import Shape
from study.g57.independent.audit import HERE, common
from study.g57.independent.geometry import chains_of, divide
from study.g57.independent.pairs import cumulative, decompose

FIX = json.loads(
    (Path(__file__).parent / "fixtures/g57_independent/case.json").read_text()
)


def example():
    opt = FIX["choices"]
    parent = FIX["parent"]
    low, high, targets = {}, {}, {}
    for k in parent:
        low[k] = frozenset(opt) if k == "r" else frozenset()
        high[k] = frozenset().union(low[k], *FIX["bands"][k])
        bands = tuple((i, tuple(v)) for i, v in enumerate(FIX["bands"][k]))
        n = 1 + sum(2 ** len(v) - 1 for _, v in bands)
        targets[k] = Target(k, k, low[k], high[k], bands, n, "", "")
    return Shape(
        "case",
        "case",
        "split",
        0,
        0,
        tuple(parent),
        parent,
        {},
        {b: (b,) for b in opt},
        opt,
        low,
        high,
        targets,
    )


class CoupledLocations(unittest.TestCase):
    def test_exact_partition(self):
        shape = example()
        stages, regions, _, tested = divide(shape, chains_of(shape))
        self.assertEqual(stages, ("n", "e"))
        self.assertLess(len(regions), tested)
        observed = Counter()
        for i, x in enumerate(regions):
            for y in regions[:i]:
                self.assertFalse(common(x.choices, y.choices))
            observed.update(product(*x.choices.values()))
        expected = set()
        for p in product(*shape.choices.values()):
            a, b, c, d = p
            if (c in {"n", "e"} or d == "n") and not (a in {"n", "e"} and b == "n"):
                continue
            if c == "e" and a != "e":
                continue
            expected.add(p)
        self.assertEqual(observed, Counter(expected))
        self.assertEqual(sum(r.total for r in regions), len(expected))
        self.assertLess(len(expected), shape.total)

    def test_effect_interaction(self):
        data = {(a, b): (s, g, l) for a, b, s, g, l in FIX["matrix"]}
        entries = {i: r for i, s, d, r in decompose(data)}
        self.assertEqual(entries[1, 1], (2, 2, 0))
        self.assertEqual(entries[0, 1], (0, 0, 0))

    def test_full_witnesses(self):
        for name in ("manifest.tsv", "pairs_manifest.tsv"):
            for r in read(HERE / name):
                self.assertEqual(digest(HERE / r["file"]), r["sha256"])
        for t in read(HERE / "pair_trees.tsv.gz"):
            result = parse(t["newick"])
            self.assertEqual(sum(k.startswith("tbu") for k in result), 362)
        checks = list(read(HERE / "pairs.tsv"))
        self.assertEqual(len(checks), 11)
        self.assertEqual({int(r["placements"]) for r in checks}, {2293235712000})
        self.assertEqual({int(r["interaction_score"]) for r in checks}, {0})

    def test_full_comparison(self):
        _, summary = cumulative(HERE.parents[1])
        by = {row[:6]: row[6:] for row in summary}
        self.assertEqual(
            by["strict", "split", "complete", "native", "0", "1:1"],
            (20474, 20437, 35, 0, 2),
        )
        self.assertEqual(
            by["working", "split_deferred", "complete", "native", "0", "1:1"],
            (20475, 20439, 36, 0, 0),
        )
