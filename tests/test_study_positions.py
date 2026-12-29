"""G42 conditions, placement histograms and the separate structure-only extension."""

import unittest
from collections import Counter
from fractions import Fraction

from tibo.ledger import Ledger
from tibo.study_release import EXPECTED, POSITIONS, SENSITIVITY


class PlacementEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=POSITIONS)

    def test_aggregates_are_not_single_tree_events(self):
        doc = self.ledger.doc
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[SENSITIVITY])
        self.assertEqual((len(doc["studyPlans"]), len(doc["classifications"])), (31, 124))
        self.assertEqual((len(doc["historyProfiles"]), len(doc["formProfiles"])), (4212, 936))
        self.assertFalse(doc["events"])
        self.assertEqual(len(doc["branchDecisions"]), 11764)
        with self.assertRaises(ValueError):
            self.ledger.tree("g42.common.strict.split")
        with self.assertRaises(ValueError):
            self.ledger.placements("common", "working", "native", "0", "3:2")
        with self.assertRaises(ValueError):
            self.ledger.placements("region-2", "strict", "native")
        with self.assertRaises(ValueError):
            self.ledger.placements("common", "strict", "363")

    def test_original_controls_and_placement_classes(self):
        data = self.ledger.placements("g40", "strict", "native", sources=True)
        self.assertEqual(data["study"], "plan.g42")
        self.assertTrue(data["full_split_feasible"])
        self.assertFalse(data["trait_rescored"])
        self.assertEqual((data["coverage"]["known"], data["coverage"]["state1"]), ("137", "28"))
        self.assertEqual(
            (data["controls"]["g29_score"], data["controls"]["unique_score"]), ("17", "5")
        )
        (row,) = data["spectrum"]
        self.assertEqual((row["optima"], row["placements"]), ("0,2,3", "2293235712000"))
        self.assertTrue(
            {"lit16.g42", "lit16.g29", "lit16.g41", "lit16.chen"}
            <= {r["id"] for r in data["sources"]}
        )
        witness = self.ledger.row("g42.results.witnesses", (row["witness"],))["row"]
        self.assertEqual(len(witness["owners"].split(",")), 48)
        self.assertEqual("a42-" + witness["sha256"][:20], row["witness"])
        # The archived G29 tree and the original coverage request keep their own meaning.
        (h,) = self.ledger.histories("g28_strict", "marine", "all", "0", "1:1")
        self.assertEqual(h["score"], 17)

    def test_common_and_differences(self):
        for region in ("common", "region-1", "region-2"):
            data = self.ledger.placements(region, "working", "native")
            self.assertEqual(data["study"], "plan.g42joint")
            self.assertEqual(data["policy"], "split_deferred")
            self.assertFalse(data["full_split_feasible"])
            self.assertEqual(data["limits"]["one_gain"], "none")
            self.assertEqual(len(data["spectrum"]), 6)
            totals = Counter()
            for r in data["spectrum"]:
                self.assertEqual(int(r["outer"]) - int(r["inner"]), int(r["placements"]))
                self.assertNotIn("witness", r)
                totals[int(r["score"])] += Fraction(r["fraction"])
            self.assertEqual(totals, {4: Fraction(12, 25), 5: Fraction(13, 25)})
        row = self.ledger.placements("region-1", "strict", "native")["region"]
        self.assertEqual(row["placements"], "4586471424000")
        self.assertEqual(len(row["new_positions"].split(",")), 2)
        self.assertEqual(row["possible_in"], "chen-contracted")

    def test_all_subsets(self):
        counts = Counter()
        for r in self.ledger.rows("g42.subsets"):
            mask = int(r["mask"])
            working = r["layer"] == "working"
            self.assertEqual(r["all_positions"], str(int(bool(mask & (10 if working else 31)))))
            counts[r["layer"], r["all_positions"]] += 1
            if r["all_unique"] == "1":
                self.assertEqual(r["all_positions"], "1")
        self.assertEqual(
            counts,
            {("working", "1"): 48, ("working", "0"): 15, ("strict", "1"): 62, ("strict", "0"): 1},
        )
        comparisons = list(self.ledger.rows("g42.comparison"))
        self.assertEqual(len(comparisons), 360)
        self.assertEqual({r["proportional"] for r in comparisons}, {"1"})

    def test_extra_unit_never_receives_a_trait(self):
        unit = "tbu07fccddb797fd96916a3"
        rows = self.ledger.query(unit)["followup"]["plan.g42joint"]["structural_extension"]
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertEqual(
                (r["extensions_each"], r["unit"], r["high_records"]), ("1", unit, "577")
            )
            self.assertEqual(r["low_placements"], r["projected"])
            self.assertEqual(r["high_placements"], r["projected"])
            self.assertEqual(r["outside_common"], "1")
            expected = "i10-n00057/b91806b913ecd9d48000d" if r["layer"] == "working" else ""
            self.assertEqual(r["extra_outside_in"], expected)
            found = self.ledger.row("g42.grafts", (r["layer"], r["policy"], "i10-n00065"))["row"]
            self.assertEqual(found["depth"], "0")
            self.assertFalse(set(found) & {"score", "optima", "trait", "state"})
