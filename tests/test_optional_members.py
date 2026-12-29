"""G39. Small exhaustive checks and direct assertions against published numerical rows."""

import json
import subprocess
import tempfile
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from types import SimpleNamespace

from tibo import ROOT
from tibo.optional_contractions import OUT, cap, splits
from tibo.optional_counts import CELL, COUNTS, check_cell, compare, compile_worker, plan
from tibo.optional_input import AUDIT, Design, block_chain
from tibo.optional_query import query
from tibo.optional_scores import RESULTS, classify, membership, part, solve, verify_rows
from tibo.quartet_rows import direction, distances, integers
from tibo.systematics import rows

CASE = json.loads((ROOT / "tests/fixtures/g39/cases.json").read_text())


class OptionalTests(unittest.TestCase):
    def test_messages_against_four_points(self):
        left, right, c, d, e = (CASE[k] for k in ("L", "R", "C", "D", "e"))
        samples = {v: ("", v) for v in e}
        questions = {"O": (left + right, c, d), "I": (c, left, right)}
        trees = CASE["trees"]
        header = b"".join(plan(9, samples, questions, len(trees)))
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "count"
            compile_worker(exe)
            out = subprocess.check_output([str(exe)], input=header + "\n".join(trees).encode())
            for invalid in CASE["bad_trees"]:
                bad = b"".join(plan(9, samples, questions, 1)) + invalid.encode()
                res = subprocess.run([str(exe)], input=bad, check=False, capture_output=True)
                self.assertNotEqual(res.returncode, 0, invalid)
        cursor = iter(CELL.iter_unpack(out))
        for raw in trees:
            matrix = distances(integers(raw.encode()))
            for q in questions:
                for tip in e:
                    roles = ([tip], left + right, c, d) if q == "O" else (left, right, [tip], c)
                    arms = [matrix.keys() & set(values) for values in roles]
                    votes = Counter(direction(matrix, *leaves) for leaves in product(*arms))
                    expected = (*map(len, arms), *(votes[i] for i in range(4)))
                    self.assertEqual(next(cursor), expected, (q, tip, raw))
                    check_cell(q, expected)
        self.assertIsNone(next(cursor, None))

    def test_denominators_and_mismatched_bytes(self):
        good = next(rows(AUDIT / "cells.tsv.gz"))
        cell = tuple(int(good[c]) for c in ("x", "z", "y", "d", "xz", "xy", "yz", "u"))
        check_cell("O", cell)
        self.assertRaises(ValueError, check_cell, "O", (*cell[:7], cell[7] + 1))
        self.assertRaises(ValueError, check_cell, "O", (2, *cell[1:]))
        ref = {"O": CELL.pack(*cell)}
        altered = {"O": CELL.pack(*cell[:4], cell[4] + 1, cell[5] - 1, *cell[6:])}
        self.assertRaises(
            ValueError, compare, good["panel"], good["locus"], [good["unit"]], altered, ref
        )

    def test_missing_single_tie_and_halves(self):
        self.assertEqual(part([])["vote"], "missing")
        mixed = [(i, str(i), votes) for i, votes in enumerate(CASE["mixed"])]
        self.assertEqual(part(mixed[:1])["vote"], "single")
        self.assertEqual(part(mixed)["vote"], "mixed")
        self.assertEqual(part(mixed)["min_A"], "0.5")
        grade, _ = classify([(i, str(i), votes) for i, votes in enumerate(CASE["odd_deficit"])])
        self.assertEqual(
            (grade["vote"], grade["even"], grade["odd"], grade["unanimous"]),
            ("A", "A", "mixed", ""),
        )
        self.assertEqual(cap([Fraction(1, 2), Fraction(3, 4)]), Fraction(1, 2))

    def test_block_and_conflict_controls(self):
        blocks = CASE["blocks"]
        d = SimpleNamespace(
            options={"working": set(blocks)}, blocks=blocks, low=set(), group=sorted
        )
        a, b, c = blocks

        def entry(unit, q, vote, panel="z24-loci"):
            return {
                "unit": unit,
                "panel": panel,
                "question": q,
                "window": "own",
                "vote": vote,
                "unanimous": vote,
            }

        tests = membership(
            [
                entry(a, "O", "B"),
                entry(b, "I", "C"),
                entry(c, "O", "A"),
                entry(c, "I", "B", "onekp-uncontracted"),
            ]
        )
        members, (strict, defer) = solve(d, "working", "split", tests)
        self.assertEqual([r["block_status"] for r in members], ["conflict", "conflict", "free"])
        self.assertEqual((strict["ways"], defer["ways"]), (0, 4))
        partial = {"low": set(), "high": {a}}
        self.assertRaises(
            ValueError, block_chain, {"bands": "low/high", "ways": "2"}, partial, blocks
        )
        self.assertEqual(splits(integers(CASE["trees"][4].encode()))[1], set())

    def test_partition_and_real_boundaries(self):
        d = Design()
        self.assertEqual(
            (len(d.low), len(d.options["working"]), len(d.options["strict"])), (362, 91, 148)
        )
        self.assertEqual(tuple(map(len, d.zones("z24-loci"))), (142, 5, 1713, 6264, 6255))
        self.assertEqual(tuple(map(len, d.zones("onekp-loci"))), (2, 0, 67, 314, 311))
        self.assertFalse(d.samples("chen-loci"))
        verify_rows("members", rows(RESULTS / "members.tsv"))
        verify_rows("bounds", rows(RESULTS / "bounds.tsv"))
        totals = [(r["layer"], r["ways"], r["n_high"], r["fixed_362"]) for r in query()["bounds"]]
        self.assertEqual(
            totals, [("working", "64", "368", "optional"), ("strict", "512", "372", "optional")]
        )

    def test_material_and_uncertain_split(self):
        item = query("tbm008243", panel="z24-loci", locus="5428")
        self.assertEqual(item["cell"]["sizes"], [1, 99, 1178, 5609])
        self.assertEqual(item["cell"]["B"], 652731354)
        self.assertEqual(item["profiles"][0]["vote"], "mixed")
        self.assertEqual(item["layers"]["working"]["direct"], "free")
        self.assertEqual(query("tbm008243", panel="chen-loci")["status"], "not_registered")
        self.assertRaises(ValueError, query, "tbm008243", question="Ostar", window="joint")
        self.assertRaises(ValueError, query, "tbm008243", panel="unexpected")
        self.assertRaises(ValueError, query, "tbm008243", locus="5428")
        self.assertRaises(ValueError, query, "../")

    def test_propagation_is_not_a_vote(self):
        item = query("tbm014650", panel="onekp-loci", question="I")
        strict = item["layers"]["strict"]
        self.assertIsNone(item["layers"]["working"])
        self.assertEqual((strict["direct"], strict["block_status"]), ("free", "out"))
        self.assertEqual(len(strict["exclude_sources"].split(",")), 3)
        self.assertEqual(item["profiles"][0]["vote"], "missing")

    def test_treatment_sensitivity(self):
        markers = list(rows(OUT / "splits.tsv"))
        self.assertEqual(len(markers), 410)
        self.assertFalse(any(int(r["added"]) for r in markers))
        self.assertEqual(sum(int(r["removed"]) for r in markers), 133919)
        limits = list(rows(OUT / "limits.tsv"))
        self.assertEqual(len(limits), 24)
        self.assertTrue(all(float(r["max_possible"]) < 0.5 < float(r["after_U"]) for r in limits))
        self.assertEqual(Counter(r["before"] for r in limits), {"B": 4, "C": 20})
        self.assertEqual([r["ways"] for r in rows(OUT / "sensitivity.tsv")], ["2", "2"])
        self.assertEqual(
            sum(int(r["units"]) * int(r["loci"]) for r in rows(COUNTS / "ledger.tsv")), 117108
        )


if __name__ == "__main__":
    unittest.main()
