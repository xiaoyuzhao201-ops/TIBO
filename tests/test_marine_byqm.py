from unittest import TestCase

from study.g104.verify import HERE, audit
from tibo.systematics import rows


class MarineBYQM(TestCase):
    def test_overlap(self):
        audit()
        records = list(rows(HERE / "results/samples.tsv"))
        self.assertEqual([r["run"] for r in records if r["alias"] == "BYQM"], ["ERR2040705"])
        self.assertEqual(sum(bool(r["run"]) for r in records), 5)
        queries = list(rows(HERE / "results/reports.tsv"))
        self.assertEqual(len(queries), 10)
        self.assertEqual(
            {r["query"] for r in queries if r["hits"] == "1"},
            {"PRJEB21674", "ERX2099762", "ERS1829767", "SAMEA104170749", "alias"},
        )
