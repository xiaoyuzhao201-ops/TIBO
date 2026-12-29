"""G38 paired evidence. Synthetic branching cases live only in tests/fixtures."""

import json
import subprocess
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

from tibo import ROOT
from tibo.hydrolea import check_examples, query, witness
from tibo.hydrolea_balance import balance
from tibo.hydrolea_counts import MAIN, STATES, decode, partition, verify_record
from tibo.hydrolea_input import CELLS, Design, compile_switch
from tibo.hydrolea_scores import RESULTS, entries, resolution, run, transitions
from tibo.hydrolea_witness import OUTPUT
from tibo.quartet_rows import direction, distances, integers
from tibo.systematics import rows


class SwitchTests(unittest.TestCase):
    def test_exhaustive_on_small_polytomies(self):
        fixture = json.loads((ROOT / "tests/fixtures/g38/cases.json").read_text())
        x, y, d = fixture["roles"]
        endpoints = fixture["endpoints"]
        limit = max((*x, *y, *d, *endpoints))
        trees = fixture["trees"]
        # The worker gets roles X,D,Y. Its output uses X,Z1,Z2,Y,D.
        parts = [f"{limit} {' '.join(map(str, endpoints))}", "1"]
        for arm in (x, d, y):
            parts.append(" ".join(map(str, [len(arm), *arm])))
        parts += [
            f"1 {limit}",
            "1",
            f"0 {limit}",
            " ".join(f"{k} {k}" for k in range(1, limit + 1)),
            "1",
            "1 0",
            "1 0",
            str(len(trees)),
            *trees,
        ]
        with tempfile.TemporaryDirectory() as tmp:
            worker = Path(tmp) / "tip_switch"
            compile_switch(worker)
            proc = subprocess.run(
                [str(worker)],
                input="\n".join(parts) + "\n",
                text=True,
                capture_output=True,
                check=True,
            )
            for raw, out in zip(trees, proc.stdout.splitlines(), strict=True):
                matrix = distances(integers(raw.encode()))
                arms = [sorted(set(arm) & matrix.keys()) for arm in (x, y, d)]
                m = [
                    len(arms[0]),
                    *(int(z in matrix) for z in endpoints),
                    len(arms[1]),
                    len(arms[2]),
                ]
                counts = [0] * 24
                for a, b, c in product(*arms):
                    votes = []
                    for j, z in enumerate(endpoints):
                        if z in matrix:
                            vote = direction(matrix, a, z, b, c)
                            counts[4 * j + vote] += 1
                            votes.append(vote)
                    if len(votes) == 2:
                        counts[8 + 4 * votes[0] + votes[1]] += 1
                cell = tuple(map(int, out.split()))
                self.assertEqual(cell, tuple(m + counts), raw)
                verify_record(cell)
            for corrupt in ("(1,2,2);", "(1,(2));", "((1,2);", "(1,9);", "(1,2);(3,4);"):
                p = subprocess.run(
                    [str(worker)],
                    check=False,
                    input="\n".join(parts[:-1] + [corrupt]) + "\n",
                    text=True,
                    capture_output=True,
                )
                self.assertNotEqual(p.returncode, 0)

    def test_margins_presence_and_partition(self):
        r = next(r for r in rows(CELLS / "switches.tsv.gz") if r["joint"])
        cell = decode(r)
        for joint in ("", "AA:0", "AX:1", "AA:1,AA:1"):
            self.assertRaises(ValueError, decode, {**r, "joint": joint})
        self.assertRaises(ValueError, verify_record, (*cell[:1], 2, *cell[2:]))
        self.assertRaises(ValueError, verify_record, (*cell[:-1], -1))
        self.assertRaises(ValueError, partition, cell, cell, cell)

    def test_missing_single_and_invalid(self):
        r = next(r for r in rows(CELLS / "switches.tsv.gz") if r["joint"])
        one = [(0, decode(r))]
        self.assertEqual(transitions(one, "all")["vote_18512"], "single")
        self.assertEqual(transitions(one, "half1")["result"], "missing")
        self.assertEqual(balance([], "18512")["addition_xy"], "")
        self.assertEqual(balance(one, "18513")["addition_xy"], "0")
        self.assertRaises(ValueError, balance, one, "not_a_tip")
        self.assertRaises(ValueError, entries, one, "typo", False)
        self.assertRaises(ValueError, transitions, one, "half2")
        self.assertEqual(resolution("xy", "yz"), "different_counters")
        self.assertEqual(resolution("xy", "xy"), "same_counter")
        self.assertEqual(resolution("xz", "xy"), "one_counter")

    def test_witness_tampering(self):
        r = next(rows(OUTPUT / "examples.tsv"))
        witness(r)
        self.assertRaises(
            ValueError, witness, {**r, "word": next(k for k in STATES if k != r["word"])}
        )
        self.assertRaises(ValueError, witness, {**r, "z2": r["z1"]})


class HydroleaStudy(unittest.TestCase):
    test_id = "g33-11bf80839b25ad5ae9eb"

    def test_primary(self):
        run()
        main = list(rows(RESULTS / "primary.tsv"))
        self.assertEqual(len(main), 30)
        self.assertEqual(
            Counter(r["result"] for r in main),
            {"both_support": 15, "one_support": 1, "neither": 14},
        )
        self.assertEqual({int(r["usable"]) for r in main}, {115, 117, 97, 99})
        self.assertEqual(check_examples()["examples"], 323)

    def test_design(self):
        d = Design()
        self.assertEqual((len(d.context), len(d.tests), len(d.large)), (12, 6, 138))
        self.assertEqual(len(set(d.markers())) * 353, 97428)
        self.assertEqual(len(d.coding["z24-loci.literal_runs"]), 6765)
        self.assertEqual(d.coding["z24-loci.literal_runs"], d.coding["z24-loci.same_unit"])
        self.assertEqual(d.scopes[MAIN + ".small"][1], "small")

    def test_balance(self):
        data = query(self.test_id, "34", "3.0")
        a, b = data["post_hoc_balance"]
        self.assertEqual(
            (a["baseline"], int(a["n_added"]), a["initial"], a["pooled"]),
            ("18512", 109, "xy", "mixed"),
        )
        self.assertAlmostEqual(float(a["base_xy"]), 0.52865, 5)
        for row in (a, b):
            for k in ("xz", "xy", "yz", "unresolved"):
                self.assertAlmostEqual(
                    float(row["total_" + k]),
                    float(row["substitution_" + k]) + float(row["addition_" + k]),
                )
        self.assertEqual(len(query(self.test_id)["primary"]), 5)

    def test_example_and_empty(self):
        e = query(self.test_id, "34", "3.0", change="BB")["example"]
        r = query(self.test_id, "34", "3.0", gene=e["gene"])["locus"]
        self.assertEqual(r["paired"]["BB"], int(e["n"]))
        row = next(
            r
            for r in rows(CELLS / "switches.tsv.gz")
            if r["scope"] == "34" and r["test"] == self.test_id and r["z1"] != r["z2"]
        )
        missing = query(self.test_id, "34", row["version"], gene=row["gene"])["locus"]
        self.assertIsNone(missing["paired"])
        self.assertTrue(any(x is None for x in missing["endpoints"].values()))
        self.assertRaises(ValueError, query, self.test_id, "34", "1.1")
        self.assertRaises(ValueError, query, self.test_id, "34", "4.0", "invalid")
        self.assertRaises(ValueError, query, self.test_id, "3.0", "3.0", change="AA")
        self.assertRaises(ValueError, query, "../")
