"""The same printed blank, zero or interval can require different explanations."""

import json
import unittest
from unittest.mock import patch

from study.tel_explanations.audit import audit
from study.tel_explanations.examples import build
from tibo import ROOT
from tibo.study_explain import Explanations, QueryError

FOLDER = ROOT / "study/tel_explanations"


class Explain(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x = Explanations()

    def facts(self, query):
        return self.x.explain(*query.split())["facts"]

    def test_zero_null(self):
        a = self.facts("panel 1.1 z24-loci")
        b = self.facts("panel 2.1 z24-loci")
        self.assertEqual(a["complete"]["value"], 0)
        self.assertIsNone(a["both"]["value"])
        self.assertEqual(b["complete"]["value"], 12)
        self.assertEqual(b["both"]["value"], 0)

    def test_retest(self):
        x = self.facts("quartet 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601")
        self.assertEqual(x["omission"]["code"], "original_failed")
        self.assertEqual([x[s + "_Z"]["value"] for s in ("native", "loci", "paired")], [None, "B", "B"])
        y = self.facts("quartet 2.1 z24-contracted i10-n08258 b5e0c163e91f7a5816aac tbm008235")
        self.assertEqual(y["omission"]["code"], "failed")
        self.assertIsNone(y["paired_Z"]["value"])

    def test_diagnostics(self):
        x = self.facts("joint strict 7 tbm015165 i10-n09963")
        self.assertEqual(x["layer"]["code"], "hard_infeasible")
        self.assertIsNone(x["membership"]["value"])
        self.assertEqual(x["deferred_membership"]["code"], "same")
        y = self.facts("joint strict 6 tbm021496 i10-n09963")
        self.assertEqual(y["witness"]["value"], [46, 47])
        self.assertEqual(y["vote_tbm014709"]["code"], "no_observations")

    def test_boundary(self):
        a = self.facts("rate li23 same_source")
        b = self.facts("rate li23 drop.li23-s32")
        self.assertIsNone(a["every_optimum"]["value"])
        self.assertIsNone(a["at_least_one"]["value"])
        self.assertEqual(b["every_optimum"]["code"], "empty_set")
        self.assertEqual(b["at_least_one"]["value"], "[3,3]")
        c = self.facts("rate li23 counterfactual_Ruppia")
        self.assertEqual(c["matching"]["code"], "counterfactual")

    def test_rejection(self):
        for bad in ("joint strict 7 unknown", "site 2.1 bad", "root unknown 1",
                    "panel 3.0 z24-loci", "g73", "g77", "__dict__", "../other"):
            with self.assertRaises(QueryError):
                self.facts(bad)
        other = Explanations()
        with patch("tibo.study_files.fetch", return_value=b"case\troot\nfree\t1\n"):
            with self.assertRaisesRegex(ValueError, "changed research table"):
                other.explain("root", "free", "1")

    def test_original_keys(self):
        obj = build(self.x)
        self.assertEqual(obj, json.loads((FOLDER / "examples.json").read_text()))
        for entry in obj["examples"].values():
            for group in entry["basis"]:
                for row in group["rows"]:
                    values = [row[c] for c in group["keys"]]
                    direct = self.x.book.row(group["role"], values)
                    self.assertEqual(direct["row"], row)
                    self.assertEqual(direct["digest"], group["sha256"])
        sources = self.x.explain("rate", "li23", "full", sources=True)["sources"]
        self.assertIn("lit16.li23", [r["id"] for r in sources])

    def test_audit(self):
        self.assertEqual(audit(), json.loads((FOLDER / "audit.json").read_text()))
