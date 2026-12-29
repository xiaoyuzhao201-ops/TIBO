import json
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from unittest import TestCase

from tibo.marine_external_edges import BASE, HOME, MODES, rows, score_table


class ExternalEdges(TestCase):
    def test_paths(self):
        base = HOME / "results"
        for name, digest in json.loads((base / "manifest.json").read_text()).items():
            self.assertEqual(sha256((base / name).read_bytes()).hexdigest(), digest)
        paths = list(rows(base / "paths.tsv"))
        self.assertEqual(len(paths), 53)
        self.assertEqual(sum(int(x["isolated"]) for x in paths), 48)
        self.assertEqual(
            [(x["locus"], x["changed"]) for x in paths if int(x["changed"])],
            [("5870", "30"), ("6498", "15"), ("6544", "20"), ("6875", "18")],
        )
        self.assertTrue(all(not x["removable"] for x in paths))
        self.assertEqual(
            [x["locus"] for x in paths if x["isolated"] == "0" and x["changed"] == "0"], ["5404"]
        )

    def test_annotations(self):
        data = list(rows(HOME / "results/quartets.tsv"))
        self.assertEqual(len(data), 1241)
        expected = {
            (x["locus"], x["pattern"]): int(x["count"])
            for x in rows(BASE / "results/patterns.tsv")
            if x["batch"] == "full" and x["position"] != "-1"
        }
        self.assertEqual(
            Counter((x["locus"], "".join(x[k] for k in MODES)) for x in data), expected
        )
        self.assertEqual(
            Counter(
                x["locus"]
                for x in data
                if x["ceiling"] and Decimal(x["ceiling"]) >= Decimal("0.990")
            ),
            {"6544": 10},
        )
        for row in data:
            row["position"] = int(row["position"])
            for k in MODES:
                if row[k + "_max"]:
                    row[k + "_max"] = Decimal(row[k + "_max"])
        thresholds = score_table(data)
        self.assertEqual(len(thresholds), 226)
        for mode in MODES:
            high = max(x["hi_closed"] for x in thresholds if x["mode"] == mode and x["pass_C"])
            self.assertEqual(high, Decimal("0.897" if mode in ("base", "change_L") else "0.884"))
