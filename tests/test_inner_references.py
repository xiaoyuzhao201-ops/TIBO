import unittest

from tibo.inner_references import assemble


class InnerTests(unittest.TestCase):
    def test_raw_and_unavailable(self):
        results = assemble()
        self.assertIn("z24-raw\trequired\t41\t6\t2\t10\t0", results["summary.tsv"])
        self.assertIn("z24-raw\tany_side\t41\t6\t0\t0\t1", results["summary.tsv"])
        self.assertEqual(results["records.tsv"].count("\tuntestable\t"), 4)
        self.assertEqual(results["subsets.tsv"].count("\n"), 285)
