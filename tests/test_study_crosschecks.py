"""Cases with identical names, missing arms, and separately successful screens."""

import unittest
from unittest.mock import patch

from tibo.ledger import Ledger
from tibo.study_crosschecks import CROSSCHECKS, CrosscheckResources
from tibo.study_crosschecks_checks import check, histories, withdrawals
from tibo.study_distribution import inputs
from tibo.study_release import CONDITIONS, EXPECTED


class Crosschecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.book = Ledger(release=CROSSCHECKS)

    def test_parent_and_replay(self):
        doc = self.book.doc
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[CONDITIONS])
        self.assertEqual(len(doc["evidenceFiles"]), 651)
        self.assertEqual(len(doc["classifications"]), 124)
        check(CrosscheckResources())
        self.assertEqual(len(inputs(CROSSCHECKS)), 672)

    def test_witness(self):
        anchor = "tbu7ce8abb114fdc25669a3"
        for mask, omit, ways in (("7", "0", "1"), ("7", "1", "1"), ("6", "0", "1"), ("6", "1", "2")):
            row = self.book.row("g66.witness.states", ("strict", "i10-n09963", anchor, mask, omit))["row"]
            self.assertEqual((row["conflicts"], row["ways"]), ("0", ways))
        self.assertEqual(self.book.row("g67.results.summary", ("g40", "testable"))["row"]["remaining"], "11")

    def test_untestable(self):
        case = self.book.query("g68.results.scenarios", where=("p21", "same_source"), sources=True)
        self.assertTrue(case["sources"])
        self.assertEqual(case["row"]["status"], "untestable")
        self.assertEqual(case["row"]["classes"], "18")
        self.assertEqual(self.book.row("g65.results.summary", ("p21",))["row"]["classes"], "7")
        self.assertEqual(self.book.row("g68.results.scenarios", ("p21", "drop.p21-s0218"))["row"]["classes"], "18")

    def test_tampering(self):
        files = CrosscheckResources()
        read = files.read

        def changed(role):
            for r in read(role):
                if role == "g66.results.cohorts" and r["index"] == "0":
                    r["count"] = str(int(r["count"]) + 1)
                if role == "g68.results.scenarios" and r["case"] == "same_source":
                    r["status"] = "testable"
                yield r

        with patch.object(files, "read", changed):
            with self.assertRaisesRegex(ValueError, "complementary"):
                withdrawals(files)
            with self.assertRaisesRegex(ValueError, "identity"):
                histories(files)
