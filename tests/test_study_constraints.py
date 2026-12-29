"""Check joint infeasibility, condition-specific views and G37 contrasts in the third TEL edition."""

import unittest
from fractions import Fraction

from tibo.ledger import Ledger
from tibo.study_constraints import CONSTRAINTS
from tibo.study_followup import FOLLOWUP
from tibo.study_release import EXPECTED


class JointMembership(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=CONSTRAINTS)

    def test_research_parent_and_no_witness_trees(self):
        d = self.ledger.doc
        self.assertEqual(d["researchBundles"][0]["parent"]["digest"], EXPECTED[FOLLOWUP])
        self.assertEqual((len(d["classifications"]), len(d["memberSets"])), (99, 35814))
        self.assertEqual((len(d["studyPlans"]), len(d["branchDecisions"])), (26, 11764))
        self.assertFalse(d["events"])
        g40 = [c for c in d["classifications"] if c["study"] == "plan.g40"]
        self.assertEqual(len(g40), 9)
        self.assertTrue(
            all(
                c["terminals"] == 22005 and c["topology"].startswith("file.g40.views.") for c in g40
            )
        )
        for name, m in (("working.split", 19), ("working.all", 174), ("strict.all", 10)):
            with self.assertRaisesRegex(ValueError, f"infeasible with {m} conflicts"):
                self.ledger.tree("g40." + name)
        for view in (
            "g40.working.split.witness",
            "g40.strict.split_deferred.witness",
            "g40.working.baseline",
        ):
            with self.assertRaises(ValueError):
                self.ledger.tree(view)

    def test_single_group_not_an_all_group_solution(self):
        item = self.ledger.query("i10-n00065")["followup"]
        self.assertEqual(item["plan.g39"]["main"][0]["ways"], "64")
        conditions = {(v["layer"], v["policy"]): v for v in item["plan.g40"]["conditions"]}
        no = conditions["working", "split"]
        self.assertFalse(no["feasible"])
        self.assertFalse(no.keys() & {"marginal", "bounds", "view"})
        scoped = conditions["working", "split_deferred"]
        self.assertEqual((scoped["deferred"], scoped["marginal"]["ways_after"]), (22, "64"))
        strict = conditions["strict", "split"]
        self.assertEqual((strict["deferred"], strict["marginal"]["ways_after"]), (0, "512"))
        self.assertEqual(strict["bounds"]["max_records"], "586")
        self.assertEqual(strict["bounds"]["max_units"], "372")

    def test_new_unique_group_and_g28_are_separate(self):
        actual = self.ledger.query("i10-n00069", view="g40.strict.split", members=True)
        self.assertEqual((actual["state"], len(actual["records"])), ("displayed", 10))
        self.assertEqual(actual["historicalExtension"]["status"], "many")
        (entry,) = actual["followup"]["plan.g40"]["conditions"]
        self.assertEqual(entry["state"], "unique")
        self.assertEqual(entry["bounds"]["low"], entry["bounds"]["high"])
        self.assertEqual(entry["bounds"]["min_units"], "6")
        self.assertEqual(entry["marginal"]["ways_before"], "2")
        self.assertEqual(entry["marginal"]["ways_after"], "1")
        archived = self.ledger.query(entry["bounds"]["low"], members=True)
        self.assertEqual(archived["records"], actual["records"])
        self.assertEqual(
            self.ledger.query("i10-n00069", view="g37.whole.strict")["state"], "not_displayed"
        )

    def test_conflict_reaches_actual_material_and_both_halves(self):
        block = "b49855e3ed099d2c17476"
        keys = ("working", "split", "i10-n00468", block, "out", "i10-n00496", block, "in")
        result = self.ledger.query("g40.results.paths", where=keys, sources=True)
        source = {r["id"] for r in result["sources"]}
        self.assertTrue(
            {"lit16.g40", "lit16.g39", "lit16.z24", "lit16.onek", "lit16.chen"} <= source
        )
        self.assertEqual(result["row"]["kind"], "excluded")
        self.assertIn("i10-n00474/", result["row"]["second_path"])
        proof = {r["question"]: r for r in result["direct"]}
        self.assertEqual((proof["O"]["n"], proof["I"]["n"]), ("235", "158"))
        self.assertEqual((proof["O"]["action"], proof["I"]["action"]), ("out", "in"))
        self.assertTrue(
            all(
                r["record"] == "tbm002004" and r["vote"] == r["half0"] == r["half1"] == "C"
                for r in proof.values()
            )
        )
        with self.assertRaises(ValueError):
            self.ledger.query("g40.results.paths", where=("strict", *keys[1:]))

    def test_full_scope_deltas_reconcile_with_the_old_columns(self):
        test = "g33-c2d467617a732679a6a7"
        data = self.ledger.query(test)["followup"]
        missing, measured = data["plan.scope37audit"]
        self.assertEqual((missing["NS_xz"], missing["SM_xz"], missing["NM_xz"]), ("", "", ""))
        record = data["plan.scope37"]["effects"][1]
        for tag in ("xz", "xy", "yz", "unresolved"):
            a, b, c = (measured[field + "_" + tag] for field in ("NS", "SM", "NM"))
            self.assertEqual((record["N_" + tag], record["S_" + tag]), (c, b))
            self.assertAlmostEqual(float(a) + float(b), float(c))
        self.assertLess(Fraction(measured["SM_xz"]), Fraction(1, 200))
        self.assertGreater(Fraction(measured["NS_xz"]), Fraction(17, 100))
