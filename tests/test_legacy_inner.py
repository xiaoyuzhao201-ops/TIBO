import unittest

from tibo.legacy_contrast import assemble as contrasts
from tibo.legacy_inner import assemble
from tibo.legacy_inner_counts import register


class LegacyInnerTests(unittest.TestCase):
    def test_replay(self):
        data = assemble()
        self.assertEqual(len(data["pairs"]), 4288)
        self.assertEqual(data["summary.tsv"].count("\tK_only\n"), 8)
        self.assertEqual(data["summary.tsv"].count("\tZ_only\n"), 8)
        self.assertEqual(data["summary.tsv"].count("\tneither\n"), 32)
        self.assertEqual(
            [
                r["tip"]
                for r in register()
                if not r["eligible"] and r["version"] == "2.1"
            ],
            ["9134", "9143"],
        )

    def test_margin_at_tie(self):
        text = contrasts()["limits.tsv"]
        self.assertIn("tbm006320\tK\tpaired\t1\t32\t60\t0\tmixed\t1/2", text)
        self.assertIn("tbm006320\tK\tloci\t1\t32\t61\t0\tA\t16/31", text)
