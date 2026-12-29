"""The p7 increment, its reader and logical checks against one-field variants."""

import json
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from study.tel_projections.compare import compare
from tibo.ledger import Ledger
from tibo.study_distribution import inputs
from tibo.study_files import fetch
from tibo.study_projections import COMBINATIONS, PROJECTIONS, ProjectionResources
from tibo.study_projections_checks import check
from tibo.study_release import load_public


class ProjectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.book = Ledger(release=PROJECTIONS)

    def test_extension(self):
        for field, old in load_public(release=COMBINATIONS).items():
            if field not in ("release", "researchBundles"):
                new = self.book.doc[field]
                self.assertEqual(new[:len(old)] if isinstance(old, list) else new, old, field)
        self.assertEqual((len(inputs(PROJECTIONS)), len(inputs(PROJECTIONS, True))), (747, 40))
        self.assertFalse(any(p.startswith("site/") for p in inputs(PROJECTIONS)))
        check(ProjectionResources())

    def test_distinct_absences(self):
        cases = Counter((r["window"], r["available"], r["joined"])
                        for r in self.book.rows("g85.results.profiles"))
        self.assertEqual(cases, {("native", "1", "0"): 52, ("loci", "1", "0"): 48,
                                 ("paired", "1", "0"): 48, ("paired", "0", ""): 4, ("loci", "0", ""): 4})
        for side, actual in (("in", "0"), ("out", "16")):
            r = self.book.row("g85.results.summary", ["g40", "native", "joined", side])["row"]
            self.assertEqual((r["original"], r["remaining"]), ("19", actual))
        r = self.book.row("g85.results.decisions",
                          "g40 i10-n00496 b49855e3ed099d2c17476 loci joined".split())["row"]
        self.assertEqual((r["state"], r["original"], r["confirmed"]), ("unavailable", "tbm002004", ""))

    def test_different_identifiers(self):
        links = {r["record"]: r for r in self.book.rows("g89.results.links")}
        anchor, donor = links["tbm014956"], links["tbm014186"]
        self.assertEqual(anchor["donor"], donor["record"])
        self.assertNotEqual(anchor["unit"], donor["unit"])
        self.assertNotEqual(anchor["sample"], donor["sample"])
        for record in ("tbm005315", "tbm014287"):
            self.assertEqual(links[record]["sample"], donor["sample"])
        self.assertEqual(links["tbm005315"]["source"], donor["source"])
        self.assertNotEqual(links["tbm014287"]["source"], donor["source"])
        self.assertEqual(links["tbm014287"]["match"], "unknown")

    def test_intersection(self):
        result = compare(sources=True)
        self.assertFalse(result["independently_recounted"])
        self.assertTrue(result["sources"])
        self.assertEqual([result[k] for k in ("baseline", "common_extra", "shared", "g69_only", "g77_only")],
                         [18, 15, 33, 8, 8])
        self.assertEqual(result["target_shares"], {"d4-080.092": "208/103075", "d5-092.101": "608/20400765"})

    def test_uncoded_vs_count_zero(self):
        role = "g92.results.histories"
        for policy, new, shared, hit in (("direct", "11", "0", False), ("no_same_name", "14", "10", True)):
            r = self.book.row(role, ["d4-080.092", policy, "?", "00"])["row"]
            self.assertEqual((r["added"], r["overlap"], int(r["target"]) > 0), (new, shared, hit))
        with self.assertRaisesRegex(ValueError, "row does not exist"):
            self.book.row(role, ["d4-080.092", "direct", "0", "00"])

    def test_single_field_variants(self):
        variants = Path(__file__).with_name("fixtures") / "tel_projections.json"
        for role, target, field, before, after, message in json.loads(variants.read_text()):
            with self.subTest(role=role, field=field):
                files = ProjectionResources()
                path, keys = files.files[role]
                raw = fetch(files.base, path)
                lines = raw.decode().splitlines()
                cols = lines[0].split("\t")
                count = 0
                for i in range(1, len(lines)):
                    fields = lines[i].split("\t")
                    if [fields[cols.index(k)] for k in keys] == target:
                        self.assertEqual(fields[cols.index(field)], before)
                        fields[cols.index(field)] = after
                        lines[i] = "\t".join(fields)
                        count += 1
                self.assertEqual(count, 1)
                edited = ("\n".join(lines) + "\n").encode()
                self.assertEqual(len(edited) - len(raw), len(after) - len(before))

                def read(base, name):
                    return edited if name == path else fetch(base, name)

                with patch("tibo.study_files.fetch", read):
                    self.assertNotEqual(files.describe(role)["digest"], self.book.index["file." + role]["digest"])
                    with self.assertRaisesRegex(ValueError, message):
                        check(files)
