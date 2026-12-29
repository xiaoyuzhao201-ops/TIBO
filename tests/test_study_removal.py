"""G46 extremal cases and fixed archival evidence."""

import json
import unittest
from collections import Counter
from itertools import combinations
from pathlib import Path

from study.g40.constraints.history import Target, read
from study.g40.constraints.solver import Layer
from study.g40.constraints.storage import digest
from tibo.study_removal import endpoints, settings, types
from tibo.study_removal_results import HOME
from tibo.study_removal_witness import spread, trace

FIXTURE = json.loads((Path(__file__).parent / "fixtures/g46/layer.json").read_text())


def frame():
    targets = {}
    parent = {}
    for k, p, bands in FIXTURE["targets"]:
        parent[k] = p
        free = frozenset("".join(bands))
        targets[k] = Target(
            k,
            k,
            frozenset(),
            free,
            tuple(enumerate(bands)),
            1 + sum(2 ** len(v) - 1 for v in bands),
            "",
            "",
        )
    return Layer(targets, parent)


class StudyRemoval(unittest.TestCase):
    def test_single_source_closure(self):
        f = frame()
        terms = [(k, b, a) for k, b in f.variables() for a in ("in", "out")]
        for n in range(3):
            for picks in combinations(terms, n):
                solved = f.solve(picks)
                parents = spread(f, picks)
                if solved.conflicts:
                    self.assertTrue(
                        any(
                            (k, b, "out") in parents for k, b, a in parents if a == "in"
                        )
                    )
                    continue
                expected = {
                    (k, b, "in") for k, b in f.variables() if b in solved.lower[k]
                } | {
                    (k, b, "out") for k, b in f.variables() if b not in solved.upper[k]
                }
                self.assertEqual(parents.keys(), expected)
                for term in parents:
                    proof = trace(parents, term)
                    self.assertIn(proof[0], picks)
                    self.assertEqual(proof[-1], term)

    def test_frozen_contrast_can_differ(self):
        f = frame()
        left, right = map(tuple, FIXTURE["opposite"])
        combined = f.solve([left, right])
        original = endpoints(combined.conflicts)
        selected = {left}
        raw, dynamic, frozen = settings(
            f, selected, f.solve(selected).conflicts, original
        )
        self.assertEqual((raw, dynamic, frozen), (selected, selected, set()))
        self.assertNotEqual(f.solve(dynamic).lower, f.solve(frozen).lower)

    def test_study_masks(self):
        for masks, *expected in FIXTURE["masks"]:
            self.assertEqual(types(masks)[1:], tuple(expected))
        with self.assertRaises(ValueError):
            types([])

    def test_authenticated_results(self):
        for r in read(HOME / "manifest.tsv"):
            self.assertEqual(digest(HOME / r["file"]), r["sha256"])
        states = list(read(HOME / "summary.tsv"))
        self.assertEqual(len(states), 288)
        self.assertEqual(Counter(r["feasible"] for r in states), {"0": 24, "1": 264})
        for r in states:
            if r["feasible"] == "0":
                self.assertEqual((r["layer"], r["policy"]), ("working", "split"))
                self.assertEqual((r["unique"], r["variables_sha256"]), ("", ""))
        independent = HOME.parent / "independent/summary.tsv"
        self.assertEqual(
            Counter((HOME / "summary.tsv").read_text().splitlines()),
            Counter(independent.read_text().splitlines()),
        )

    def test_key_controls(self):
        controls = list(read(HOME / "focus.tsv"))
        self.assertEqual(len(controls), 264)
        self.assertEqual(len({r["topology"] for r in controls}), 12)
        for r in controls:
            self.assertEqual((r["original_362"], r["other"]), ("1", ""))
            if r["layer"] == "strict":
                m = int(r["mask"])
                self.assertEqual(int(r["i10_n00124"]), int(m & 5 == 5))
                self.assertEqual(int(r["i10_n00092"]), int(bool(m & 5)))
                loss = {0: 15, 1: 10, 4: 10, 5: 3}[m & 5]
            else:
                loss = 3
            self.assertEqual((int(r["score"]), r["optima"]), (loss + 2, f"0,2,{loss}"))
