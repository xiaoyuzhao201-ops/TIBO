from unittest import TestCase

from tibo.marine_identities import DATA, HOME, rows, run


class MarineIdentities(TestCase):
    def test_sensitivity(self):
        cases = {(r["source"], r["case"]): r for r in rows(HOME / "results/scenarios.tsv")}
        self.assertEqual(len(cases), 29)
        for src in ("p21", "li23"):
            self.assertEqual(cases[src, "same_source"]["status"], "untestable")
            self.assertEqual(cases[src, "common"]["classes"], "18")
        self.assertEqual(cases["p21", "drop.p21-s0218"]["classes"], "18")
        self.assertEqual(cases["p21", "drop.p21-s0215"]["score3"], "0")
        self.assertEqual(cases["li23", "counterfactual_Ruppia"]["classes"], "7")

    def test_minima(self):
        records = list(rows(HOME / "results/minimal.tsv"))
        self.assertEqual(len(records), 82)
        self.assertEqual(
            {r["rules"] for r in records if r["test"] == "score_above_3"}, {"t05", "t07"}
        )
        self.assertEqual(sum(r["test"] == "same_seven" for r in records), 36)

    def test_frozen(self):
        if not (DATA / "registrations/marine/forward-balanced/coding.tsv").is_file():
            self.skipTest("full source cache absent")
        for k, v in run(None, True).items():
            self.assertEqual(v, (HOME / "results" / k).read_text())
