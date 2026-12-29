"""Make changes to empty cells, provenance or partitions fail before publication."""

import unittest
from pathlib import Path
from unittest.mock import patch

from tools.export_research import (
    Tables,
    by,
    ledger,
    membership,
    panel31,
    roles,
    windows,
)


class ResearchTables(unittest.TestCase):
    def test_digest_and_keys(self):
        source = Tables()
        headers = list(source.read(66, "conditions.tsv"))
        self.assertEqual(len(headers), 16)
        with self.assertRaises(ValueError):
            by(headers, "mask")
        self.assertEqual(len(by(headers, "layer", "mask")), 2)
        body = Path.read_bytes

        def changed(p):
            raw = body(p)
            return raw + b" " if p.name == "conditions.tsv" else raw

        with patch.object(Path, "read_bytes", changed), self.assertRaises(ValueError):
            list(Tables().read(66, "conditions.tsv"))

    def test_counts(self):
        m = membership()
        self.assertEqual(len(m["anchors"]), 20475)
        self.assertEqual(sum(len(v) for v in m["groups"].values()), 561)
        self.assertEqual(m["conditions"]["strict"]["7"]["hard_feasible"], "20474")
        s = roles()
        self.assertEqual(len(s["states"]), 32)
        self.assertIsNone(s["summary"]["working"]["0"]["hard_same"])
        self.assertEqual(s["summary"]["working"]["0"]["hard"], "0")

    def test_overlap_rejected(self):
        read = Tables.read

        def broken(t, study, name, *args, **kw):
            for r in read(t, study, name, *args, **kw):
                if name == "cohorts.tsv.gz" and r["anchors"]:
                    r["anchors"] += "," + r["anchors"].split(",")[0]
                yield r

        with patch.object(Tables, "read", broken), self.assertRaises(ValueError):
            membership()

    def test_historical_contexts(self):
        w = windows()
        self.assertEqual(len(w["questions"]), 338)
        self.assertEqual(set(w["questions"]), set(panel31()["contexts"]))
        earlier = [n for n in w["questions"] if "working" not in w["nodes"][n]]
        self.assertEqual(len(earlier), 123)
        self.assertIn("i10-n00334", earlier)

    def test_tel(self):
        data = ledger()
        self.assertEqual(
            len(data["bindings"]), data["releases"][-1]["counts"]["evidenceFiles"]
        )
        self.assertEqual(data["guide"]["release"], "p20261229.3")
        first = data["guide"]["examples"]["no_observations"]["facts"]["both"]
        other = data["guide"]["examples"]["measured_zero"]["facts"]["both"]
        self.assertEqual((first["value"], first["code"]), (None, "no_observations"))
        self.assertEqual((other["value"], other["code"]), (0, "measured_zero"))
        self.assertIn("g77.results.comparisons", data["bindings"])


if __name__ == "__main__":
    unittest.main()
