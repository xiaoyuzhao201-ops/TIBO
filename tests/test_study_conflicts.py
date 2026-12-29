"""G43–G45 remain evidence and contraction experiments in TEL, outside the event ledger."""

import unittest
from collections import Counter

from tibo.ledger import Ledger
from tibo.study_release import CONFLICTS, EXPECTED, POSITIONS


class ConflictEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=CONFLICTS)

    def test_version_and_reference_boundaries(self):
        doc = self.ledger.doc
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[POSITIONS])
        self.assertEqual(
            [p["id"] for p in doc["studyPlans"][-3:]], ["plan.g43", "plan.g44", "plan.g45"]
        )
        self.assertEqual(len(doc["classifications"]), 124)
        self.assertEqual(len(doc["evidenceFiles"]), 515)
        self.assertEqual(len(doc["branchDecisions"]), 11764)
        self.assertEqual((len(doc["historyProfiles"]), len(doc["formProfiles"])), (4212, 936))
        self.assertFalse(doc["events"])
        for k in ("g43", "g44", "g45"):
            self.assertFalse(any(r["study"] == "plan." + k for r in doc["classifications"]))
        older = Ledger(release=POSITIONS)
        with self.assertRaises(ValueError):
            older.choice("g40", "strict", 0)
        with self.assertRaises(ValueError):
            older.subset("strict", "native", 0)

    def test_same_record_different_coverage(self):
        case = self.ledger.query("tbm002004", sources=True)
        observed = case["followup"]["plan.g43"]
        self.assertEqual(len(observed["units"]), 16)
        active = {
            r["window"]: r["conflict"] for r in observed["blocks"] if r["panel"] == "z24-loci"
        }
        self.assertEqual(active, dict(native="1", paired="0", balanced="0", base_A="0"))
        self.assertTrue(
            {"lit16.g43", "lit16.g44", "lit16.g40", "lit16.z24"}
            <= {r["id"] for r in case["sources"]}
        )
        p = self.ledger.row(
            "g43.results.units", ("z24-loci", "i10-n00496", "tbubbdab3d5f01568cf441b", "native")
        )["row"]
        self.assertEqual((p["O_only"], p["paired"], p["O"], p["I"]), ("62", "158", "C", "C"))
        with self.assertRaises(ValueError):
            self.ledger.row("g43.results.units", ("z24-loci", "i10-n00496", "tbm002004", "native"))

    def test_maximal_and_maximum_are_separate(self):
        sample = self.ledger.choice("g40", "working", 0, sources=True)
        self.assertFalse(sample["maximum"] or sample["original_feasible"])
        self.assertEqual(len(sample["conflicts"]), 19)
        self.assertTrue(all(r["first_dropped"] or r["second_dropped"] for r in sample["conflicts"]))
        (block,) = sample["changed"]
        self.assertEqual(
            (block["block"], block["deferred_n"], block["n"]), ("b49855e3ed099d2c17476", "16", "9")
        )
        self.assertEqual(sample["summary"]["unique"], "6415")
        best = self.ledger.choice("g40", "working", 7)
        self.assertTrue(best["maximum"])
        self.assertEqual(best["changed"][0]["n"], "5")
        strict = self.ledger.choice("g40", "strict", 0)
        self.assertTrue(strict["maximum"] and strict["original_feasible"])
        self.assertEqual(strict["changed"], [])
        self.assertEqual(strict["summary"]["unique"], "1468")
        with self.assertRaises(ValueError):
            self.ledger.choice("g40", "strict", 1)

    def test_subset_certificates_and_contracted_control(self):
        minimum = self.ledger.subset("strict", "native", 4098, sources=True)
        self.assertEqual((minimum["score"], minimum["optima"]), (5, ((0, 2, 3),)))
        self.assertEqual({r["node"] for r in minimum["selected"]}, {"i10-n00124", "i10-n00092"})
        self.assertTrue(minimum["branch_proofs"])
        self.assertFalse(minimum["matching_panels"] or minimum["trait_rescored"])
        self.assertEqual(len(minimum["certificates_against_full"]), 6)
        direct = self.ledger.subset("strict", "native", 65535)
        self.assertEqual(direct["matching_panels"], ["chen-contracted"])
        self.assertEqual(self.ledger.subset("strict", "native", 0)["score"], 17)
        self.assertEqual(self.ledger.subset("strict", "native", 2)["score"], 10)
        self.assertEqual(self.ledger.subset("strict", "native", 4096)["score"], 12)
        for mask in (-1, 2**17, True):
            with self.assertRaises(ValueError):
                self.ledger.subset("strict", "native", mask)
        with self.assertRaises(ValueError):
            self.ledger.subset("working", "native", 4098)
        with self.assertRaises(ValueError):
            self.ledger.subset("strict", "native", 0, cost="5:1")

    def test_aggregate_support_and_tie_counts(self):
        quantities = Counter()
        for item in self.ledger.rows("g45.results.classes"):
            n = int(item["masks"], 16).bit_count()
            self.assertEqual(n, int(item["trees"]))
            quantities[item["layer"]] += n
        self.assertEqual(quantities, {"working": 64 * 72, "strict": 131072 * 72})
        self.assertEqual(
            Counter(r["kind"] for r in self.ledger.rows("g45.support.proofs")),
            {"implied": 14, "excluded": 19},
        )
        example = self.ledger.query("i10-n00124")["followup"]["plan.g45"]
        self.assertIn("1", [r["bit"] for r in example["branches"]])
