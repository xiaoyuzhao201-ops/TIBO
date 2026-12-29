"""Independent G41 ledger, replacement policy and complete score agreement."""

import gzip
import json
import runpy
import unittest
from types import SimpleNamespace

from tibo import ROOT
from tibo.systematics import rows

HERE = ROOT / "study/g41/independent"
M = SimpleNamespace(**runpy.run_path(str(HERE / "grade.py")))


class ReplacementTests(unittest.TestCase):
    def test_all_digests(self):
        with (
            gzip.open(HERE / "ledger.tsv.gz", "rb") as a,
            gzip.open(HERE.parent / "counts/ledger.tsv.gz", "rb") as b,
        ):
            self.assertEqual(a.read(), b.read())
        summary = json.loads((HERE / "summary.json").read_text())
        self.assertEqual(list(summary), list(M.source.PANELS))
        self.assertEqual(sum(r["cells"] for r in summary.values()), 310295564)
        self.assertEqual(sum(r["G39_matched"] for r in summary.values()), 311964)

    def test_interval_scores_and_swapped_blocks(self):
        source = HERE.parent / "scores"
        self.assertEqual(
            M.g.compare(HERE / "profiles.tsv.gz", source / "profiles.tsv.gz", M.g.PROFILE, 4),
            864034,
        )
        for key in M.source.PANELS:
            file = key + ".blocks.tsv.gz"
            self.assertEqual(M.g.compare(HERE / file, source / file, M.g.BLOCK, 3), 152733)

    def test_g39_replacement_and_nonindependence(self):
        focus = M.a.FOCUS
        for key in M.source.PANELS:
            profile = [r for r in rows(HERE / (key + ".blocks.tsv.gz")) if r["node"] == focus]
            self.assertFalse(any(int(r["split_in"]) for r in profile))
            for level in ("working", "strict"):
                unresolved = [r for r in profile if r["layer"] == level and not int(r["split_out"])]
                if key == "onekp-uncontracted":
                    self.assertEqual([r["block"] for r in unresolved], ["b91806b913ecd9d48000d"])
                else:
                    self.assertEqual(len(unresolved), 6 if level == "working" else 9)

    def test_baseline_rebuild(self):
        study = ROOT / "study"
        units, *_ = M.a.registration(study)
        selected, _ = M.a.roles(study, units)
        signals = M.baseline(study, selected, units)
        self.assertEqual(set(signals), set(M.a.PANELS))
        self.assertTrue(all(seen for seen in signals.values()))


if __name__ == "__main__":
    unittest.main()
