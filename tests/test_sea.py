"""Checks against the public plant-transition summaries, with no author attachment."""

import unittest
from fractions import Fraction

from tibo.histories import slices
from tibo.sea import query, validate_paths, verify_public


class MarineStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = slices()

    def test_controls_scope(self):
        self.assertEqual(len(self.data), 39)
        self.assertEqual(len({tree.info["topology"] for tree in self.data.values()}), 26)
        hard = self.data["g27_working"]
        linked = self.data["g27_working_linked"]
        self.assertEqual(hard.records, linked.records)
        self.assertNotEqual(hard.coding, linked.coding)
        self.assertEqual(hard.info["boundary"], "exact")
        full = self.data["g28_working"]
        self.assertEqual(full.info["boundary"], "compatible")
        self.assertEqual(full.info["outside_count"], "21643")
        self.assertEqual(full.units["tbm014958"], full.units["tbm009509"])
        self.assertEqual(self.data["g28_working_min"].info["boundary"], "exact")

    def test_stored_replay(self):
        report = verify_public(False)
        self.assertEqual(report["masking"]["hard"]["changed_directions_only"], 28)
        self.assertEqual(report["records"]["exact"], 5148)

    def test_example_resolution(self):
        examples = query("g27_working")["refinement_examples"]
        self.assertEqual([(r["gains"], r["losses"]) for r in examples], [(2, 2), (3, 1), (4, 0)])
        self.assertEqual({tuple(r["trees"]) for r in examples}, {("w29-509386c96d36a46cb842",)})
        self.assertEqual(len(query("g28_strict")["refinement_examples"]), 136)
        self.assertNotIn("refinement_examples", query("g27_working", root="free"))
        self.assertNotIn("refinement_examples", query("g27_working_linked"))

    def test_rate_and_root(self):
        result = query("g27_working", rate=Fraction(9))
        self.assertEqual(result["hard_at_rate"]["optima"], [(0, 1, 12), (0, 2, 3)])
        self.assertEqual(result["hard_at_rate"]["cost"], "21")
        self.assertEqual(
            query("g28_strict", rate=Fraction(47))["hard_at_rate"]["optima"], [(0, 1, 62), (0, 2, 15)]
        )
        self.assertEqual(len(query("g28_strict")["per_resolution"]), 16)
        self.assertNotIn("paths", query("g27_working", root="free"))
        self.assertNotIn("per_resolution", query("g27_working", trait="author_form"))
        with self.assertRaises(ValueError):
            query("g27_working", rate=Fraction(0))
        with self.assertRaises(ValueError):
            query("g27_working", scope="direct", treatment="masked")

    def test_joint_paths(self):
        result = query("g27_working")
        item = next(r for r in result["paths"] if r["record"] == "tbm014958")
        self.assertEqual(item["changes"], "-|6,8")
        with self.assertRaisesRegex(ValueError, "path not equal"):
            validate_paths(
                self.data,
                [dict(item, changes="-|6,7")],
                [r for r in result["edges"] if r["record"] == "tbm014958"],
            )

    def test_missing(self):
        result = query("onekp")
        self.assertEqual(result["observations"]["evidence"], "no_observations")
        self.assertEqual(result["masking"][0]["tests"], "0")
        self.assertEqual(result["equal_cost"]["evidence"], "no_observations")
        self.assertEqual(result["equal_cost"]["ruppia"], "")
        self.assertEqual(query("g28_strict", treatment="masked")["equal_cost"]["observed"], "136")


if __name__ == "__main__":
    unittest.main()
