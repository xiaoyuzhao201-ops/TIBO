"""Audit the G73/G77 extension and make sure it cannot rewrite a p3 negative answer."""

import unittest
from collections import Counter
from fractions import Fraction
from unittest.mock import patch

from tibo.ledger import Ledger
from tibo.study_distribution import inputs
from tibo.study_explain import Explanations, QueryError
from tibo.study_release import EXPECTED, WINDOWS, load_public
from tibo.study_retests import RETESTS, RetestResources
from tibo.study_retests_checks import check, histories, outer


class Retests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=RETESTS)

    def test_registration(self):
        doc = self.ledger.doc
        parent = load_public(release=WINDOWS)
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[WINDOWS])
        for k, rows in parent.items():
            if k not in ("release", "researchBundles"):
                self.assertEqual(doc[k][:len(rows)] if isinstance(rows, list) else doc[k], rows, k)
        self.assertEqual({item["id"] for item in doc["studyPlans"][-2:]}, {"plan.g73", "plan.g77"})
        self.assertEqual(len(inputs(RETESTS)), 702)
        self.assertEqual(len(inputs(RETESTS, delta=True)), 38)
        self.assertEqual(len({r["id"] for r in doc["evidenceFiles"]}), 679)
        check(RetestResources())

    def test_distinct_questions(self):
        prior = Explanations()
        self.assertEqual(prior.book.doc["release"], WINDOWS)
        with self.assertRaises(QueryError):
            prior.explain("g73")
        old = prior.explain("panel", "1.1", "z24-loci")["facts"]
        self.assertIsNone(old["both"]["value"])
        rows = list(self.ledger.rows("g73.results.summary"))
        own = [r for r in rows if r["window"] == "own"]
        self.assertEqual(sum(int(r["O_quartets"]) for r in own), 50298092)
        self.assertEqual(Counter(r["version"] for r in own), {"1.1": 8, "2.1": 48})
        self.assertTrue(all(r["K_O"] == r["Z_O"] == "C" for r in rows))
        self.assertTrue(all(r["I_available"] == "0" and r["K_dual"] == r["Z_dual"] == ""
                            for r in own if r["version"] == "1.1"))
        self.assertEqual(Counter(r["Z_dual"] for r in rows if r["window"] == "both"), {"1": 8, "0": 40})

    def test_baselines(self):
        original = {}
        for g, fields in (("g42", ("placements",)), ("g62", ("pairs", "trees"))):
            for r in self.ledger.rows(g + ".results.spectrum"):
                if r["panel"] == "g40" and r["treatment"] == "native" and r["cost"] == "1:1" and not r.get("representative"):
                    for field in fields:
                        k = ("d1" if r["layer"] == "working" else "d4", field, r["root"], r["score"], r["optima"])
                        original[k] = r[field]
        values = {(r["profile"], r["measure"], r["root"], r["score"], r["optima"]): r["count"]
                  for r in self.ledger.rows("g77.results.spectrum") if r["profile"] in ("d1", "d4")}
        self.assertEqual(values, original)

    def test_weight_and_support(self):
        for measure, share in (("placements", "2/3"), ("pairs", "103/115"), ("trees", "571/617")):
            row = self.ledger.row("g77.results.comparisons", ("d2", "d3", measure, "0"))["row"]
            self.assertEqual(Fraction(int(row["shared"]), int(row["old"])), Fraction(share))
            self.assertEqual((row["old"], row["reweighted"]), (row["new"], "0"))
        for treatment, size in (("native", "41"), ("hide_one", "18")):
            row = self.ledger.row("g77.local.summary",
                                  (treatment, "d5", "i10-n00092,i10-n00114,i10-n00124", "trees"))["row"]
            self.assertEqual(row["classes"], size)

    def test_reject_imputed_negative(self):
        files = RetestResources()
        read = files.read

        def changed(role):
            for row in read(role):
                if role == "g73.results.summary" and row["I_available"] == "0":
                    row["Z_dual"] = "0"
                if role == "g77.results.cases" and row["conflicts"] != "0":
                    row["hard_feasible"] = "1"
                yield row

        with patch.object(files, "read", changed):
            with self.assertRaisesRegex(ValueError, "unmeasured inclusion"):
                outer(files)
            with self.assertRaisesRegex(ValueError, "G66 witness"):
                histories(files)
