import json
from collections import Counter
from hashlib import sha256
from unittest import TestCase

from study.g95.evidence import verify
from tibo.marine_external import HOME, coverage, rows, tsv


class ExternalEvidence(TestCase):
    def test_identity(self):
        verify()
        for folder in ("results", "evidence"):
            base = HOME / folder
            for name, digest in json.loads((base / "manifest.json").read_text()).items():
                self.assertEqual(sha256((base / name).read_bytes()).hexdigest(), digest)
        self.assertEqual(tsv(coverage()), (HOME / "results/references.tsv").read_text())

    def test_crossovers(self):
        full = Counter()
        changes = set()
        for r in rows(HOME / "results/patterns.tsv"):
            if r["position"] != "-1" and r["batch"] == "full":
                v = r["pattern"]
                full[v] += int(r["count"])
                if len(set(v)) > 1:
                    changes.add(r["locus"])
        self.assertEqual(changes, {"5870", "6498", "6544", "6875"})
        self.assertEqual(
            full,
            {"AAAA": 118, "BBBB": 159, "CCCC": 855, "UUUU": 26, "CCAA": 74, "BBCC": 6, "AACC": 3},
        )
        grades = list(rows(HOME / "results/grades.tsv"))
        self.assertEqual(len(grades), 16)
        for row in grades:
            self.assertEqual(row["unanimous"], "C")
            if row["scope"] == "joint":
                self.assertEqual(row["n"], "53" if row["batch"] == "full" else "46")
