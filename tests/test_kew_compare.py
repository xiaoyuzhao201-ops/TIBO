import itertools
import json
import unittest
from pathlib import Path

from tibo.kew_compare import expand, query
from tibo.kew_layers import layer_entry, state
from tibo.kew_prior import COLUMNS, RESULTS, Tests, crossing_masks, species_tree
from tibo.kew_reuse import order, permute
from tibo.kew_votes import Scope, expected
from tibo.systematics import rows

TOY = json.loads((Path(__file__).parent / "fixtures/kew33.json").read_text())


def bits(it):
    return sum(1 << (x - 1) for x in it)


class ReleaseConfrontation(unittest.TestCase):
    def test_every_projection(self):
        links = {int(k): v for k, v in TOY["links"].items()}
        tree, tips, original = species_tree(TOY["newick"].encode(), links)
        self.assertEqual(set(tips), set(links.values()))
        for i in TOY["omitted"]:
            self.assertEqual(tree.members[f"r3-l{i:05}"], 0)
        for j in range(1, len(links) + 1):
            for selected in itertools.combinations(tips, j):
                a = bits(selected)
                brute = {b for n in original[1:] if (b := tree.members[n]) & a and a & ~b and b & ~a}
                self.assertEqual(crossing_masks(a, tree, tips), brute)

    def test_exterior_encoding(self):
        u = set(range(1, 14))
        x, z, y, d = map(set, TOY["arms"])
        tests = Tests(bits(u))
        for pool in (d, {7}, d | {11, 12, 13}, set()):
            values = [bits(s) for s in (x, z, y, pool)]
            key = tests.add(*values)
            self.assertEqual(key, tests.add(*values))
            if pool:
                self.assertEqual(
                    expand(tests.matrix[-1], u), dict(zip(COLUMNS, (x, z, y, pool), strict=True))
                )
            else:
                self.assertFalse(key)
        self.assertEqual(len(tests.tests), 3)
        self.assertEqual({r["mode"] for r in tests.matrix}, {"include", "exclude"})
        with self.assertRaises(ValueError):
            expand(dict(tests.matrix[0], d="3"), u)

    def test_24_permutations_preserve_direction(self):
        old = TOY["arms"]
        v = TOY["cells"]
        sig, t = order(dict(zip(COLUMNS, map(set, old), strict=True)))
        for indices in itertools.permutations(range(4)):
            groups = {c: set(old[i]) for c, i in zip(COLUMNS, indices, strict=True)}
            key, move = order(groups)
            self.assertEqual(key, sig)
            data = [len(a) for a in groups.values()]
            for b in indices[1:]:
                pair = {indices[0], b}
                if 0 not in pair:
                    pair = set(range(4)) - pair
                data.append(v[3 + max(pair)])
            data.append(v[7])
            self.assertEqual(permute(data, move), permute(v, t))

    def test_contraction_invariants(self):
        for before in ((False, False), (True, False), (True, True)):
            self.assertEqual(layer_entry(state([]), *before), before)
            self.assertEqual(layer_entry(state(["xz"] * 3), *before), before)
            for problem in ("missing", "mixed", "single"):
                self.assertEqual(layer_entry(state(["xz", problem]), *before), (before[0], 0))
            for problem in ("xy", "yz"):
                self.assertEqual(layer_entry(state(["xz", "mixed", problem]), *before), (0, 0))

    def test_reject_version(self):
        with self.assertRaisesRegex(ValueError, "inventory"):
            expected(Scope(), {"inputs": "unrelated"})

    def test_real_lookup(self):
        item = query(test="g33-e951c44c1b2590d269b8", members=True)
        self.assertEqual([r["node"] for r in item["decisions"]], ["i10-n20653"])
        test = item["tests"][0]
        self.assertEqual(test["members"]["z"], [6798])
        self.assertEqual(test["fixed"]["z"]["runs"], "ERR5034965")
        self.assertEqual([r["vote"] for r in test["views"]["M"].values()], ["xz", "xy"])
        retained = list(rows(RESULTS / "retained.tsv"))
        self.assertEqual(len({r["id"] for r in retained}), 38)
        self.assertTrue(all(bool(int(r["disputed"])) != (r["status"] == "crossing") for r in retained))
        self.assertEqual(sum(r["g28_strict"] == "one" for r in retained), 10)
