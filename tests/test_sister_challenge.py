"""G53. Brute-force both trees, original marker order and paired missing-leaf logic."""

import json
import unittest
from collections import Counter
from itertools import product

from study.g53.checks import CHECKS, overlap
from study.g53.decomposition import TARGET
from tibo.quartet_rows import direction, distances, integers
from tibo.sister_challenge import PRIMARY, RESULTS, query, score
from tibo.sister_challenge_counts import COUNTS, ROOT, calculate, registration
from tibo.systematics import rows


class SisterTests(unittest.TestCase):
    def test_explicit_all_arms_and_scopes(self):
        fixture = json.loads((ROOT / "tests/fixtures/g53/trees.json").read_text())
        data = [
            dict(zip(("kew", "z24", "role", "runs"), line, strict=True))
            for line in fixture["registry"]
        ]
        pairs = fixture["loci"]
        trees = [[distances(integers(t.encode())) for t in pair] for pair in pairs]
        aligned = [
            [(str(i), k.encode())] + [(str(i), z.encode())] * 4 for i, (k, z) in enumerate(pairs)
        ]
        observations = calculate(data, aligned, len(aligned))
        self.assertEqual(len(observations), len(pairs) * 180)
        for r in observations:
            side = int(r["panel"] != "loci")
            scopes = r["scope"]
            pair = trees[r["position"]]
            matrix = pair[side]
            arms = [[], [], [], []]
            for a, b, role, runs in fixture["registry"]:
                if (not b and scopes != "full") or (scopes.endswith("runs") and not runs):
                    continue
                tip = (a, b)[side]
                if (
                    tip not in matrix
                    or scopes.startswith("paired")
                    and (b, a)[side] not in pair[1 - side]
                ):
                    continue
                if role == "X":
                    arms[0].append(tip)
                if role.startswith("y") and r["y"] in ("all", role):
                    arms[1].append(tip)
                if role == "Z":
                    arms[2].append(tip)
                if role == r["outer"] or role.startswith("D") and r["outer"] == "D":
                    arms[3].append(tip)
            votes = Counter(direction(matrix, *leaves) for leaves in product(*arms))
            self.assertEqual([r[k] for k in ("nx", "ny", "nz", "nw")], list(map(len, arms)))
            self.assertEqual([r[k] for k in "ABCU"], [votes[j] for j in range(4)])

    def test_legacy_sets_and_cancellation(self):
        part, _ = registration()
        self.assertEqual(list(overlap(part)), list(rows(CHECKS / "overlap.tsv.gz")))
        old = list(rows(CHECKS / "g31.tsv.gz"))
        self.assertEqual(len(old), 8)
        self.assertTrue(all(abs(float(r["old_xy"]) - float(r["new_B"])) < 1e-12 for r in old))
        markers = list(rows(CHECKS / "identity.tsv.gz"))
        self.assertEqual(len(markers), 353)
        for r in markers:
            self.assertEqual(r["IC_minus_IA"], r["B_minus_C"])
            self.assertEqual(r["extra_A"], r["extra_C"])
        self.assertEqual(len(list(rows(COUNTS / "partition.tsv.gz"))), 20475)

    def test_same_marker_different_regions(self):
        regions = list(rows(TARGET / "scores.tsv.gz"))
        self.assertEqual(len(regions), 18)
        for r in regions:
            self.assertEqual(r["vote"], "C" if r["arm"] == "X" else "A")
        self.assertEqual(regions[0]["mean_A"], "0.51551854373863")
        self.assertEqual(
            json.loads((RESULTS / "summary.json").read_text())["classifications"], {"B": 180}
        )
        info = query(PRIMARY, 0)
        self.assertEqual(info["grade"]["n"], 324)
        self.assertEqual(info["marker"]["locus"], "4471")
        with self.assertRaises(ValueError):
            query(("z24-loci", "full", "all", "C"), None)

    def test_profiles(self):
        score()


if __name__ == "__main__":
    unittest.main()
