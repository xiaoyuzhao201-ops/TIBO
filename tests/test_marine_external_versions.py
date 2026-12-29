import json
from collections import Counter
from hashlib import sha256
from unittest import TestCase

from tibo.marine_external_versions import HOME, references, rows, summarize, tsv


class Versions(TestCase):
    def test_releases(self):
        base = HOME / "results"
        for name, digest in json.loads((base / "manifest.json").read_text()).items():
            self.assertEqual(sha256((base / name).read_bytes()).hexdigest(), digest)
        self.assertEqual(tsv(references()), (base / "references.tsv").read_text())
        self.assertEqual(
            {r["locus"] for r in rows(base / "ledger.tsv") if r["has_file"] == "0"},
            {"5918", "7331"},
        )

    def test_fully_matched(self):
        path = HOME / "results"
        cells = list(rows(path / "calls.tsv"))
        self.assertEqual(len(cells), 2824)
        pairs = {(r["position"], r["R"]): r["pattern"] for r in rows(path / "pairs.tsv")}
        self.assertEqual(len(pairs), 131)
        for row in cells:
            row["pattern"] = pairs.get((row["position"], row["R"]), "")
            for key in ("position", "R", "e"):
                row[key] = int(row[key])
        self.assertEqual(tsv(summarize(cells)), (path / "grades.tsv").read_text())
        for key, n, m in [(8085, 148, 7), (8086, 135, 4)]:
            common = [r for r in cells if r["e"] == key and r["old"] and r["new"]]
            self.assertEqual((len(common), sum(r["old"] != r["new"] for r in common)), (n, m))
        hits = [
            (r["locus"], r["pattern"])
            for r in rows(path / "pairs.tsv")
            if r["pattern"][0] != r["pattern"][1] and r["pattern"][2] != r["pattern"][3]
        ]
        self.assertEqual(Counter(hits), {("6498", "BCAC"): 2, ("6875", "CACA"): 3})
