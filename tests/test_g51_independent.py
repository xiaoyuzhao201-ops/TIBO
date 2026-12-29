"""Check the G51 compressed counts against explicit small trees and all assignments."""

import json
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from types import SimpleNamespace

from study.g40.constraints.history import read
from study.g40.constraints.storage import digest
from study.g42.independent.compare import parse
from study.g51.independent.audit import HERE, frequencies
from study.g51.independent.branch import Region
from study.g51.independent.effects import interval, onset, windows
from study.g51.independent.example import find, get_front, skeleton, verify_record
from study.g51.independent.replay import LABELS, UNIT, graph, newick

FIXTURES = Path(__file__).parent / "fixtures/g51_independent"


def sample():
    f = json.loads((FIXTURES / "case.json").read_text())
    obs = f.pop("traits")
    f["blocks"] = {b: tuple(v) for b, v in f["blocks"].items()}
    return SimpleNamespace(
        **f, nodes=tuple(f["parent"]), total=prod(map(len, f["choices"].values()))
    ), obs


def all_states(shape, obs, points):
    parent = graph(shape, points)
    found = [set(), set()]
    for bits in product((0, 1), repeat=len(shape.nodes)):
        states = {**dict(zip(shape.nodes, bits)), **obs}
        delta = [s - states[parent[k]] for k, s in states.items() if parent[k]]
        found[bits[0]].add((delta.count(1), delta.count(-1)))
    return tuple(
        tuple(
            sorted(
                (x, y)
                for x, y in full
                if not any(a <= x and b <= y and (a, b) != (x, y) for a, b in full)
            )
        )
        for full in found
    )


class EminiumPlacement(unittest.TestCase):
    def test_joint_compression(self):
        shape, obs = sample()
        r = Region(shape, obs, "z", "focal", "focus")
        support = {i: r.paths(i) for i in range(1 << len(r.both))}
        actual = frequencies(r, support, r.basis())
        expected = defaultdict(Counter)
        for locations in product(*shape.choices.values()):
            points = dict(zip(shape.choices, locations))
            for label, code in LABELS.items():
                seen = obs if code is None else {**obs, "focal": code}
                front = all_states(shape, seen, points)
                expected[label, points["focus"]][front] += 1
        self.assertEqual(actual, dict(expected))

    def test_reject_wrong_assumptions(self):
        shape, obs = sample()
        for changed in ({"focal": 0}, {"left": 1}, {"b": 1}):
            with self.assertRaises(ValueError):
                Region(shape, {**obs, **changed}, "z", "focal", "focus")
        with self.assertRaisesRegex(ValueError, "root edge"):
            Region(shape, obs, "u", "focal", "focus")

    def test_exact_positive_ranges(self):
        self.assertIsNone(interval(1, 2, [(1, 1)]))
        self.assertIsNone(interval(1, 2, [(0, 2)]))
        front = (((0, 4), (1, 2), (2, 0)), ((0, 7),))
        self.assertIn((0, 1, 2, 2, 2), windows(front, "0"))
        line = (((2, 0),), ((0, 8),))
        self.assertEqual(onset(line, 3, "1"), 2)
        self.assertEqual(onset(line, 3, "free"), Fraction(10, 3))

    def test_reconstruct_named_witness(self):
        root = HERE.parents[1]
        for code in (UNIT, "ERR7618832", "tbm002004", "s06714"):
            self.assertEqual(verify_record(root, code), ("s06714", "ERR7618832"))
        with self.assertRaisesRegex(ValueError, "unknown G51"):
            verify_record(root, "incorrect")
        key = "g40", "working", "native"
        s = skeleton(root, *key[:2])
        sample = next(read(HERE / "trees.tsv.gz"))
        pos, k, old = find(HERE, key, s, sample["owner"], 0, 0, 0)
        self.assertEqual(k, int(sample["K"]))
        parents = graph(s, pos)
        self.assertEqual(parents[UNIT], sample["owner"])
        self.assertEqual(parse(sample["newick"]), parents)
        self.assertEqual(newick(parents), sample["newick"])
        row = next(read(HERE / "witnesses.tsv.gz"))
        self.assertEqual(old, get_front(row["front0"], row["front1"]))

    def test_archived_counts(self):
        for name in ("manifest", "effects_manifest", "replay_manifest"):
            for row in read(HERE / (name + ".tsv")):
                self.assertEqual(digest(HERE / row["file"]), row["sha256"])
        for r in read(HERE / "paired.tsv"):
            if not int(r["layouts"]):
                self.assertEqual(int(r["owners"]), 0)
                continue
            expected = (
                0 if r["root"] == "0" else Fraction(8, 11) if r["owners"] == "9" else 1
            )
            self.assertEqual(Fraction(int(r["different"]), int(r["layouts"])), expected)
