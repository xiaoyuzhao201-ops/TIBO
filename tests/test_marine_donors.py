import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from unittest import TestCase

from study.g89.verify import archive
from tibo.marine_donors import ALT, ANCHORS, HOME, NODE, reload_domains, rows


class DonorStudy(TestCase):
    def test_g89(self):
        links = archive()
        for a, b in [("tbm014956", "tbm014186"), ("tbm014957", "tbm014187")]:
            self.assertEqual(links[a]["donor"], b)
            self.assertNotEqual(links[a]["sample"], links[b]["sample"])
        self.assertEqual(
            {links[k]["sample"] for k in ("tbm014186", "tbm005315", "tbm014287")},
            {"SAMEA104170749"},
        )
        s = dict(reload_domains())["d4"]
        self.assertEqual(s.parent[NODE], "i10-n00080")
        self.assertEqual(s.parent[ALT], NODE)
        self.assertEqual({s.anchors[u] for u in ANCHORS}, {NODE})

    def test_g92(self):
        for study in ("g89", "g92"):
            path = HOME.parent / study / "results"
            for name, digest in json.loads((path / "manifest.json").read_text()).items():
                self.assertEqual(sha256((path / name).read_bytes()).hexdigest(), digest)
        cases = list(rows(HOME / "results/cases.tsv"))
        self.assertEqual(Counter(r["domain"] for r in cases), {"d4-092": 6, "d4-080.092": 2})
        data = {
            (r["domain"], r["policy"], r["terminal"], r["restore"]): r
            for r in rows(HOME / "results/results.tsv")
        }
        self.assertEqual(len(data), 110)
        for (k, policy, tip, m), r in data.items():
            self.assertEqual(
                int(r["classes"]) - int(r["added"]) + int(r["lost"]),
                int(data["d4-092", policy, tip, m]["classes"]),
            )
            self.assertEqual(r["total"], data[k, "native", "1", "11"]["total"])
            if m == "01":
                self.assertEqual(r["sha256"], data[k, policy, tip, "10"]["sha256"])
            if policy == "direct":
                self.assertEqual(r["target"], "0")
        for domain, share, overlap in [
            ("d4-080.092", Fraction(208, 103075), 15),
            ("d5-092.101", Fraction(608, 20400765), 23),
        ]:
            h = data[domain, "native", "1", "11"]
            self.assertEqual((int(h["classes"]), int(h["overlap"])), (41, overlap))
            self.assertEqual(Fraction(int(h["target"]), int(h["total"])), share)
        h = data["d4-080.092", "no_same_name", "?", "00"]
        self.assertEqual(Fraction(int(h["target"]), int(h["total"])), Fraction(32, 6045))

        def count(k):
            return int(data["d4-" + k, "native", "1", "11"]["total"])

        self.assertEqual(
            Fraction(count("080") + count("092") - count("080.092"), count("080.092")),
            Fraction(3, 155),
        )
