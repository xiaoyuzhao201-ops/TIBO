import unittest

from tibo.early_decisions import source
from tibo.legacy_outer import assemble
from tibo.legacy_outer_counts import HOME, plan
from tibo.systematics import rows, tsv


class OuterTests(unittest.TestCase):
    def test_coverage(self):
        cases, _, coverage = plan()
        self.assertEqual([len(cases[v][1]) for v in ("1.1", "2.1")], [2, 12])
        self.assertEqual(
            tsv(coverage), source(HOME / "counts", "coverage.tsv").read_text()
        )
        self.assertEqual(
            [r["missing"] for r in coverage if r["node"] == "i10-n00496"], ["eAC", "C"]
        )

    def test_joint_and_missing(self):
        contents = assemble()
        for name, text in contents.items():
            self.assertEqual(text, source(HOME / "results", name).read_text())
        items = list(rows(HOME / "results/summary.tsv"))
        self.assertEqual(len(items), 104)
        self.assertEqual({(r["K_O"], r["Z_O"]) for r in items}, {("C", "C")})
        self.assertEqual({r["Z_dual"] for r in items if r["version"] == "1.1"}, {""})
        self.assertEqual({r["K_dual"] for r in items if r["version"] == "2.1"}, {"0"})
        self.assertEqual(
            {r["record"] for r in items if r["Z_dual"] == "1"},
            {"tbm001601", "tbm008561"},
        )
