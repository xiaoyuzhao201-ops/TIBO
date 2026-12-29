"""Check that Kew noncoverage and cost-boundary ties survive the linked release."""

import unittest
from unittest.mock import patch

from tibo.ledger import Ledger
from tibo.study_distribution import inputs
from tibo.study_release import CROSSCHECKS, EXPECTED, FOLDERS, load_public
from tibo.study_windows import WINDOWS, WindowResources
from tibo.study_windows_checks import check, intersection, paired, ratios


class Windows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.book = Ledger(release=WINDOWS)

    def test_extension(self):
        doc = self.book.doc
        prior = load_public(release=CROSSCHECKS)
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[CROSSCHECKS])
        for k, old in prior.items():
            if k not in ("release", "researchBundles"):
                self.assertEqual(doc[k][:len(old)] if isinstance(old, list) else doc[k], old, k)
        check(WindowResources())
        self.assertEqual(len(inputs(WINDOWS, delta=True)), 32)
        self.assertEqual(len(inputs(WINDOWS)), 687)
        self.assertIn(FOLDERS[CROSSCHECKS] + "/public.tel.json.gz", inputs(WINDOWS, delta=True))

    def test_common_arms(self):
        missing = self.book.row("g70.counts.coverage",
                                ("2.1", "i10-n00496", "b49855e3ed099d2c17476", "tbm002004", "9137"))
        self.assertEqual(missing["row"]["missing"], "LC")
        measured = self.book.row("g70.results.summary",
                                 ("2.1", "z24-loci", "i10-n02923", "b2e10813dc4f2518755a0", "tbm001601"))
        self.assertEqual(measured["row"]["state"], "Z_only")

    def test_boundary_ties(self):
        self.assertEqual(intersection(["[3,7]", "[3,3]", "[3,4]"]), "[3,3]")
        self.assertEqual(intersection(["(3,7)", "[3,3]"]), "-")
        for source, scenario, status, exact, allows in (
            ("p21", "full", "testable", "(1,3)", "[1,3]"),
            ("p21", "drop.p21-s0218", "testable", "(2,3)", "[2,3]"),
            ("li23", "drop.li23-s32", "testable", "-", "[3,3]"),
            ("li23", "same_source", "untestable", "-", "[3,3]"),
            ("li23", "counterfactual_Ruppia", "counterfactual", "(1,3)", "[1,3]"),
        ):
            r = self.book.row("g74.results.summary", (source, scenario))["row"]
            self.assertEqual((r["status"], r["all_roots_only_2"], r["all_roots_allows_2"]),
                             (status, exact, allows))

    def test_reject_unknown_as_pass_and_displaced_locus(self):
        files = WindowResources()
        read = files.read

        def changed(role):
            for r in read(role):
                if role == "g70.results.pairs":
                    r["locus"] = ""
                if role == "g74.results.summary" and r["case"] == "same_source":
                    r["status"] = "testable"
                yield r

        with patch.object(files, "read", changed):
            with self.assertRaisesRegex(ValueError, "quartet"):
                paired(files)
            with self.assertRaisesRegex(ValueError, "sample status"):
                ratios(files)
