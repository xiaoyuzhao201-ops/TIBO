"""Offline assertions and adversarial checks for the G46–G63 TEL bundle."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tibo.ledger import Ledger
from tibo.study_conditions import CONDITIONS, FOLDER, ConditionResources, normalized_requests
from tibo.study_conditions_checks import check, windows
from tibo.study_files import fetch
from tibo.study_release import CONFLICTS, EXPECTED, projection


class Conditions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=CONDITIONS)

    def test_boundaries(self):
        doc = self.ledger.doc
        self.assertEqual(doc["researchBundles"][0]["parent"]["digest"], EXPECTED[CONFLICTS])
        self.assertEqual(len(doc["classifications"]), 124)
        self.assertEqual(len(doc["branchDecisions"]), 11764)
        self.assertEqual([p["id"] for p in doc["studyPlans"][-18:]],
                         [f"plan.g{i}" for i in range(46, 64)])
        self.assertEqual(fetch(self.ledger.files.base, FOLDER + "/requests.tsv.gz"),
                         normalized_requests())
        check(ConditionResources())

    def test_hard_and_deferred(self):
        row = self.ledger.row
        hard = row("g46.results.summary", ("g40", "working", "7", "split"))["row"]
        deferred = row("g46.results.summary", ("g40", "working", "7", "split_deferred"))["row"]
        self.assertEqual((hard["feasible"], hard["unique"]), ("0", ""))
        self.assertEqual((deferred["feasible"], deferred["unique"]), ("1", "6415"))
        self.assertEqual(row("g49.results.joint", ("strict",))["row"]["feasible"], "10573")
        self.assertEqual(row("g61.results.cases", ("g40", "7", "paired"))["row"]["conflicts"], "18")
        with self.assertRaises(ValueError):
            row("g61.results.cases", ("g40", "paired", "7"))

    def test_sources_and_ties(self):
        focal = self.ledger.query("g60.results.comparison", where=("8670",), sources=True)
        self.assertTrue(focal["sources"])
        self.assertEqual(focal["row"]["slip"], "23411")
        self.assertEqual(focal["row"]["special_collection"], "23760")
        primary = self.ledger.row("g62.results.primary", ("g40", "strict", "", "native", "0", "1:1"))
        self.assertEqual(primary["row"]["tree_classes"], "18")
        self.assertEqual(primary["row"]["one_gain_trees"], "0")

    def test_tampering(self):
        files = ConditionResources()
        read = files.read

        def altered(role):
            for row in read(role):
                if role == "g61.results.cases" and row["mask"] == "0":
                    row["feasible"] = "1"
                yield row

        with patch.object(files, "read", altered), self.assertRaisesRegex(ValueError, "window graph"):
            windows(files)
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d) / FOLDER
            folder.mkdir(parents=True)
            (folder / "public.tel.json.gz").write_bytes(b"bad")
            with self.assertRaises((OSError, ValueError)):
                Ledger(d, CONDITIONS)
        doc = self.ledger.doc
        bad = [*doc["evidenceFiles"][:-1], dict(doc["evidenceFiles"][-1], keys=["panel"])]
        with self.assertRaisesRegex(ValueError, "projection"):
            projection(dict(doc, evidenceFiles=bad))
