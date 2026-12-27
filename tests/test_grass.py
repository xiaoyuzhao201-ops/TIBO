"""G35 projected original forks, specimen logic and matched comparisons."""

import json
import unittest
from fractions import Fraction

from tibo import ROOT
from tibo.grass import Grass, independent
from tibo.grass_counts import measure, unpack
from tibo.grass_profiles import grouped, majority
from tibo.grass_result import aliases, collapse
from tibo.grass_source import OUTPUT, literal
from tibo.grass_trees import Forks
from tibo.quartet_rows import integers
from tibo.systematics import rows
from tibo.window_counts import exact


class ForkTests(unittest.TestCase):
    def setUp(self):
        case = json.loads((ROOT / "tests/fixtures/grass35.json").read_text())
        self.groups = tuple(sum(1 << k for k in tips) for tips in case["quadrants"])
        self.trees = {
            k: Forks(integers(case[k].encode()))
            for k in ("tree", "rerooted", "other", "restricted", "absent")
        }

    def run_case(self, *keys):
        return measure(self.groups, [self.trees[k] for k in keys], True)

    def test_root_and_fourth_direction(self):
        sizes, margins, joint, after = self.run_case("tree", "rerooted", "other")
        self.assertEqual(sizes, (1, 1, 1, 4))
        self.assertEqual(margins, [(1, 1, 1, 1)] * 3)
        self.assertEqual(joint, {"AAA": 1, "BBC": 1, "CCB": 1, "UUU": 1})
        self.assertEqual(after[0][0], (0, 0, 0, 0))
        self.assertEqual(after[0][6], (1, 1, 1, 0))
        self.assertEqual(after[1][3], (0, 1, 1, 1))
        self.assertEqual(after[2][5], (1, 0, 1, 1))

    def test_same_leaves_and_absence(self):
        sizes, margins, joint, _ = self.run_case("tree", "restricted")
        self.assertEqual(sizes, (1, 1, 1, 2))
        self.assertEqual(margins, [(0, 1, 1, 0), (2, 0, 0, 0)])
        self.assertEqual(joint, {"BA": 1, "CA": 1})
        s, v, h, _ = self.run_case("tree", "restricted", "absent")
        self.assertEqual(s, (1, 1, 0, 2))
        self.assertEqual(v, [(0, 0, 0, 0)] * 3)
        self.assertFalse(h)
        self.assertEqual(majority(v[0]), "missing")
        self.assertEqual(majority((0, 0, 0, 1)), "mixed")

    def test_exclusions(self):
        for tree in ((1, 1), (-1, 0), ((1,), 2)):
            with self.assertRaises(ValueError):
                Forks(tree)
        with self.assertRaises(ValueError):
            measure((1, 2, 3, 4), [self.trees["tree"]])
        row = {"x": "1", "z": "1", "y": "1", "d": "2"}
        for cell in ("AA:1,AA:1", "AA:1", "AA:2,BB:0", "AUU:2", "XA:2"):
            with self.assertRaises(ValueError):
                unpack(dict(row, cells=cell), 2)
        self.assertEqual(literal("a__t___note", "t"), ("a", True))
        self.assertEqual(literal("t__a.1___note", "t"), ("a", False))
        self.assertEqual(literal("a.main__t", "t"), ("a", False))

    def test_roles_and_equivalence(self):
        x, z, y, d = self.groups
        match = aliases({"a": self.groups, "b": (y, d, x, z), "c": (x, z, d, y), "d": (z, x, d, y)})
        self.assertEqual(match, {"a": "a", "b": "a", "c": "c", "d": "a"})
        self.assertEqual(collapse([]), "not_challenged")
        self.assertEqual(collapse(["missing"]), "uncovered")
        self.assertEqual(collapse(["xz", "missing"]), "partial")
        self.assertEqual(collapse(["xz", "mixed"]), "insufficient")
        self.assertEqual(collapse(["xz", "xy", "missing"]), "counter")
        self.assertEqual(collapse(["xz", "yz"]), "counter")
        self.assertEqual(collapse(["xz", "xz"]), "supports")

    def test_split_weight_and_strict_threshold(self):
        weights = grouped([(0, 13, 0, 0), (313, 0, 0, 0)])
        self.assertEqual(Fraction(weights[0], sum(weights)), Fraction(1, 2))
        self.assertEqual(majority(weights), "mixed")
        self.assertEqual(grouped([(0, 0, 0, 0), (0, 0, 0, 0)]), (0, 0, 0, 0))
        only = grouped([(0, 0, 0, 0), (1, 0, 0, 0)])
        self.assertEqual(exact([(0, weights), (1, only)])[0]["vote"], "mixed")
        self.assertEqual(exact([(0, weights), (1, only), (2, only)])[0]["vote"], "xz")


class GrassStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = Grass()

    def test_summaries(self):
        s = self.g.summary
        self.assertEqual(
            (s["cases"], s["primary"], s["primary_classes"], s["classes"]), (1064, 60, 44, 45)
        )
        self.assertEqual(s["shared_counters"], ["i10-n07643"])
        self.assertFalse(s["additional_contractions"])
        self.assertEqual(s["nodes"]["supports"], 1)
        self.assertEqual(s["views"]["whole_strict"]["groups"], 1081)
        self.assertEqual(independent(), {"profiles": 384, "parts": 768, "patterns": 394})
        self.assertTrue(all(not int(r["opposite"]) for r in rows(OUTPUT / "contrasts.tsv.gz")))

    def test_full_and_partial(self):
        branch = self.g.query("i10-n06054", remove=3347)
        self.assertEqual(branch["branch"]["state"], "supports")
        self.assertEqual(branch["branch"]["slots"], "9")
        self.assertEqual(branch["branch"]["total"], "7")
        self.assertTrue(all(r["after"] == "uncovered" for r in branch["withdrawal"]))
        self.assertEqual(branch["branch"]["strict"], "0")
        incomplete = self.g.query("i10-n06371")
        self.assertEqual(incomplete["branch"]["state"], "partial")
        self.assertEqual(incomplete["branch"]["covered_opponents"], "3")
        self.assertEqual(self.g.query("i10-n01423")["branch"]["state"], "uncovered")

    def test_opposed_and_same_quartet(self):
        test = "g33-aa83cf93a13161247c7c"
        item = self.g.query(test, gene="4471", quartet=(4193, 4196, 4130, 4202), members=True)
        self.assertEqual(item["locus"]["panels"][-1]["joint"], {"ABBAB": 1})
        self.assertEqual(self.g.query(test, gene="4942")["locus"]["panels"][-1]["joint"], {"BBBBB": 1})
        k = self.g.query("SRR16103887")["material"]
        self.assertEqual(
            (k["left"], k["original"], k["accepted"]), ("4196", "Ischaemum indicum", "Polytrias indica")
        )
        with self.assertRaisesRegex(ValueError, "not in"):
            self.g.query(test, gene="4471", quartet=(4196, 4193, 4130, 4202))
        with self.assertRaisesRegex(ValueError, "unknown"):
            self.g.query("g33-xyz")
        with self.assertRaisesRegex(ValueError, "unrelated"):
            self.g.query(test, remove=4039)
        with self.assertRaisesRegex(ValueError, "unknown"):
            self.g.query(test, gene="invalid")

    def test_single_exterior_change(self):
        trial = self.g.query("g33-ccd787eba5bf46743321", remove=4039)
        self.assertEqual(trial["material"]["run"], "ERR7620818")
        records = trial["withdrawal"]
        self.assertEqual(
            [(r["usable"], r["vote"]) for r in records[:2]], [("287", "mixed"), ("287", "xy")]
        )
        self.assertTrue(all(r["vote"] == r["half0"] == r["half1"] == "xy" for r in records[3::2]))
        d = self.g.query("i10-n07351", remove=4039)
        self.assertEqual(d["branch"]["working"], "1")
        self.assertEqual(d["withdrawal"][0]["after"], "counter")


if __name__ == "__main__":
    unittest.main()
