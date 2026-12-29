from unittest import TestCase

from tibo.marine_projection import DATA, HOME, count, rows, run


class MarineProjection(TestCase):
    def test_closed_spectrum(self):
        table = list(rows(HOME / "results/summary.tsv"))
        self.assertEqual(len(table), 58)
        cases = {r["case"]: r for r in table}
        for name, n, k in [
            ("free", 88476813550125, 18),
            ("p21", 4458393225, 7),
            ("li23", 361129851225, 18),
            ("joint", 4458393225, 7),
        ]:
            r = cases[name]
            self.assertEqual((int(r["local_pairs"]), int(r["classes"])), (n, k))
        results = list(rows(HOME / "results/spectrum.tsv"))
        self.assertEqual(len(results), 18 * 58)
        for name, r in cases.items():
            sub = [x for x in results if x["case"] == name and int(x["local_pairs"])]
            self.assertEqual(len(sub), int(r["classes"]))
            self.assertEqual(sum(int(x["local_pairs"]) for x in sub), int(r["local_pairs"]))
            if r["classes"] == "7":
                self.assertTrue(all("0,2," in x["optima"] and int(x["score"]) >= 4 for x in sub))

    def test_alternative_triples(self):
        tips = tuple((c, (((0, 1, 1, 1), 1),)) for c in "abc")
        self.assertEqual(sum(count(tips, ()).values()), 3)
        self.assertEqual(sum(count(tips, (("a", "b", "c"),)).values()), 1)
        self.assertFalse(count(tips, (("a", "b", "c"), ("b", "c", "a"))))

    def test_frozen(self):
        if not (DATA / "registrations/marine/forward-balanced/coding.tsv").is_file():
            self.skipTest("full source cache absent")
        for k, v in run(None, original=True).items():
            self.assertEqual(v, (HOME / "results" / k).read_text())
