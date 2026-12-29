from collections import Counter, defaultdict
from unittest import TestCase

from study.g80 import verify
from study.g83.audit import thresholds
from tibo.marine_no_borrowing import HOME, preferences
from tibo.systematics import rows, tsv


class MarineEvidence(TestCase):
    def test_links(self):
        self.assertEqual(tsv(verify.archive()), (verify.HERE / "records.tsv").read_text())
        sources = rows(verify.HERE / "sources.tsv")
        self.assertEqual(len({r["file"] for r in sources}), 24)

    def test_class_counts(self):
        hist = defaultdict(lambda: defaultdict(Counter))
        for r in rows(HOME / "results/spectrum.tsv"):
            h = hist[r["policy"], r["profile"]][r["terminal"]]
            key = int(r["score"]), r["optima"]
            for v in key[1].split("|"):
                root, g, l = map(int, v.split(","))
                self.assertEqual(root, 0)
                self.assertEqual(g + l, key[0])
            self.assertNotIn(key, h)
            h[key] = int(r["count"])
            self.assertGreater(h[key], 0)
        ref = hist["native", "d5"]["1"].keys() - hist["native", "d4"]["1"].keys()
        self.assertEqual(len(ref), 23)
        for r in rows(HOME / "results/comparisons.tsv"):
            a, b = [hist[r["policy"], d][r["terminal"]].keys() for d in ("d4", "d5")]
            self.assertLessEqual(a, b)
            self.assertEqual(
                [len(a), len(b), len(b - a), len(a & ref), len((b - a) & ref)],
                [int(r[k]) for k in ("d4", "d5", "extra", "original_d4", "original_extra")],
            )
        for r in rows(HOME / "results/preferences.tsv"):
            h = hist[r["policy"], r["profile"]]
            result = preferences(h)
            self.assertEqual(result, {k: int(r[k]) for k in result})
            self.assertEqual(thresholds(h), tuple(result[k] for k in ("only0", "only1", "either")))
        self.assertEqual(sum(len(v) for v in hist.values()), 14)

    def test_coverage(self):
        census = rows(HOME / "results/census.tsv")
        self.assertEqual(
            [
                (
                    int(r["records"]),
                    int(r["one"]),
                    int(r["unknown"]) + int(r["zero"]) + int(r["one"]),
                )
                for r in census
            ],
            [(259, 28, 362), (227, 22, 362), (205, 16, 362)],
        )
