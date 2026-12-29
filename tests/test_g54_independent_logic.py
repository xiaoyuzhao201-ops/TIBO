"""Independent G54 signed-support changes, unrooted quartet counts and archived outputs."""

import json
import unittest
from fractions import Fraction
from itertools import product
from pathlib import Path
from types import SimpleNamespace

from study.g40.constraints.history import Target, read
from study.g40.constraints.solver import Layer
from study.g40.constraints.storage import digest
from study.g54.independent.audit import HERE
from study.g54.independent.delta import Series
from study.g54.independent.focus import AtLeaf, score
from study.g54.independent.merge import role

FIXTURES = Path(__file__).parent / "fixtures"


class SeriesAndQuartets(unittest.TestCase):
    def test_deferred_to_active(self):
        x = json.loads((FIXTURES / "g49_independent/inputs.json").read_text())
        blocks = frozenset(x["blocks"])
        targets = {
            k: Target(
                k, k, frozenset(), blocks, ((0, blocks),), 2 ** len(blocks), "", ""
            )
            for k in x["parents"]
        }
        model = SimpleNamespace(
            frame=Layer(targets, x["parents"]),
            members=lambda k, bs: (k + "".join(sorted(bs)),),
        )
        toggles = [tuple(v) for v in x["toggle"]]
        before = {v: x["base"].get(":".join(v), 0) for v in model.frame.variables()}
        for policy in ("split", "whole"):
            runs = Series(model, before, {0: toggles}, policy)
            for keep in product((0, 1), repeat=len(toggles)):
                flips = frozenset(v for v, t in zip(toggles, keep) if t)
                row, raw, new, edges = runs.derive(flips)
                self.assertEqual((row, raw, new), runs.family.solve(flips))
                self.assertEqual(edges, runs.family.active(flips)[1])
                runs.family.explicit(flips, raw, new)
            self.assertEqual(runs.zero, runs.derive(frozenset())[0])

    def test_orientation_and_polytomy(self):
        examples = json.loads((FIXTURES / "g54_independent/trees.json").read_text())
        for tree, expected in examples:
            t = AtLeaf(tree.encode(), 1)
            for question in ("O", "I"):
                r = t.result(({2}, {3}, {4}), question)
                self.assertEqual(r[4:], tuple(expected))
                self.assertEqual(
                    r[:4],
                    (int(1 in t.tips), 1, 1, 1)
                    if question == "O"
                    else (1, 1, int(1 in t.tips), 1),
                )
                self.assertEqual(t.result(({2}, {3}, set()), question)[4:], (0,) * 4)
        with self.assertRaises(ValueError):
            AtLeaf(b"(1,1,2);", 1)

    def test_parity_and_regions(self):
        x = json.loads((FIXTURES / "g49_independent/inputs.json").read_text())
        _, even, odd = score({int(j): r for j, r in x["fractions"].items()})
        self.assertEqual(even[1], 3)
        self.assertEqual(even[-2:], (Fraction(2, 3), Fraction(1, 2)))
        self.assertEqual(odd[-2:], (Fraction(1, 2), Fraction(1, 2)))
        for branch, i, o in (("PLK", "L", "A"), ("PKR", "R", "A"), ("P", "C", "C")):
            self.assertEqual(
                [
                    role(set(branch), "K", q, {"K": ("L", "R")}, {"K": "P"})
                    for q in ("I", "O")
                ],
                [i, o],
            )
        self.assertEqual(role(set(), "K", "O", {}, {"K": "P"}), "D")
        with self.assertRaises(ValueError):
            role(set(), "K", "I", {}, {"K": "P"})

    def test_archive(self):
        for table in ("logic_manifest.tsv", "focus_manifest.tsv"):
            for r in read(HERE / table):
                self.assertEqual(digest(HERE / r["file"]), r["sha256"])
        self.assertEqual(
            digest(HERE / "solutions.tsv.gz"),
            digest(HERE.parent / "results/solutions.tsv.gz"),
        )
