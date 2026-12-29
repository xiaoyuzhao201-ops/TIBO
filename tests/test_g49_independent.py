"""Brute-force the cross-condition witness logic on small synthetic instances."""

import json
import unittest
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from types import SimpleNamespace

from study.g40.constraints.history import Target, read
from study.g40.constraints.provenance import decide
from study.g40.constraints.solver import Layer
from study.g40.constraints.storage import digest
from study.g49.independent.audit import HERE
from study.g49.independent.logic import Family
from study.g49.independent.merge import direction, selected
from study.g49.independent.thresholds import grade, margin

FIXTURE = json.loads(
    (Path(__file__).parent / "fixtures/g49_independent/inputs.json").read_text()
)


class CrossChecks(unittest.TestCase):
    def test_per_material_union(self):
        # Check loss of a contributor while another remains, and substitution
        # within a flag. A simple OR of all deltas would give the wrong result.
        for raw in range(8):
            for delta in range(8):
                left = {k for k in range(3) if raw >> k & 1}
                flip = {k for k in range(3) if delta >> k & 1}
                self.assertEqual(
                    bool(selected({1: left} if left else {}, {1: flip})),
                    any((k in left) != (k in flip) for k in range(3)),
                )
        self.assertEqual(direction("I", "C", "B", "C"), 4)
        self.assertEqual(direction("O", "B", "B", "B"), 10)
        self.assertEqual(direction("O", "mixed", "C", "C"), 0)

    def test_remove_then_leave_one(self):
        raw = {int(j): row for j, row in FIXTURE["fractions"].items()}
        fractions = {
            j: tuple(Fraction(c, sum(r)) for c in r[:3]) for j, r in raw.items()
        }
        even = {j: r[2] for j, r in fractions.items() if j % 2 == 0}
        before, after = margin(even, range(8))
        self.assertEqual(before, Fraction(1, 2))
        self.assertEqual(after[4], 1)
        self.assertEqual(after[3], before)
        for removed in range(-1, 8):
            words, bounds = grade(fractions, removed)
            for n, half in enumerate((None, 0, 1)):
                left = [
                    r
                    for j, r in raw.items()
                    if j != removed and (half is None or j % 2 == half)
                ]
                self.assertEqual(
                    words[n * 2 : n * 2 + 2], (str(len(left)), decide(left))
                )
                if len(left) >= 2:
                    self.assertEqual(
                        bounds[n],
                        min(
                            sum(Fraction(v[2], sum(v)) for v in sample) / len(sample)
                            for sample in combinations(left, len(left) - 1)
                        ),
                    )
                else:
                    self.assertEqual(bounds[n], "")

    def test_mutable_conflicts(self):
        parents = FIXTURE["parents"]
        blocks = frozenset(FIXTURE["blocks"])
        targets = {
            k: Target(
                k, k, frozenset(), blocks, ((0, blocks),), 2 ** len(blocks), "", ""
            )
            for k in parents
        }

        def name(k, picked):
            return (k + "".join(sorted(picked)),)

        model = SimpleNamespace(frame=Layer(targets, parents), members=name)
        variables = tuple(model.frame.variables())
        base = {v: FIXTURE["base"].get(":".join(v), 0) for v in variables}
        toggle = [tuple(v) for v in FIXTURE["toggle"]]
        family = Family(model, base, {0: toggle})
        options = []
        for bits in product((0, 1), repeat=len(base)):
            included = {
                k: {b for (n, b), flag in zip(variables, bits) if n == k and flag}
                for k in parents
            }
            s, t = included["S"], included["T"]
            if s.isdisjoint(t) and s | t <= included["P"]:
                options.append(
                    {(*v, "in" if bit else "out") for v, bit in zip(variables, bits)}
                )
        for bits in product((0, 1), repeat=len(toggle)):
            flips = {v for v, flag in zip(toggle, bits) if flag}
            requested = family.raw ^ flips
            edges = {
                (x, y)
                for x, y in combinations(sorted(requested), 2)
                if not any({x, y} <= s for s in options)
            }
            self.assertEqual(edges, family.active(flips)[1])
            retained = requested - set().union(*edges)
            attainable = [s for s in options if retained <= s]
            fixed = set.intersection(*attainable)
            expected = "".join(
                "+" if (*v, "in") in fixed else "-" if (*v, "out") in fixed else "?"
                for v in variables
            )
            _, raw, added = family.solve(flips)
            self.assertEqual(raw.decode("ascii"), expected)
            family.explicit(flips, raw, added)

    def test_archive(self):
        for r in read(HERE / "logic_manifest.tsv"):
            self.assertEqual(digest(HERE / r["file"]), r["sha256"])
        self.assertEqual(
            digest(HERE / "solutions.tsv.gz"),
            digest(HERE.parent / "results/solutions.tsv.gz"),
        )
        pairs = Counter(r["locus"] for r in read(HERE / "strict_conflicts.tsv.gz"))
        self.assertEqual((len(pairs), set(pairs.values())), (41, {2}))
        lost = list(read(HERE / "losses.tsv.gz"))
        self.assertEqual(len(lost), 50)
        self.assertEqual(
            {(x["hard_feasible"], x["min_units"], x["max_units"]) for x in lost},
            {("1", "67", "68")},
        )
