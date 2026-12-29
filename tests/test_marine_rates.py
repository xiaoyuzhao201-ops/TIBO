from collections import defaultdict
from unittest import TestCase

from tibo.marine_rates import HOME, rows, spans, windows


class MarineRates(TestCase):
    def test_interval_closure(self):
        stored = defaultdict(list)
        for r in rows(HOME / "results/windows.tsv.gz"):
            for k in (
                "trees",
                "min_gain",
                "max_gain",
                "allows_0",
                "allows_1",
                "allows_2",
                "only_0",
                "only_1",
                "only_2",
            ):
                r[k] = int(r[k])
            stored[r["case"], r["root"]].append(r)
        self.assertEqual(sum(map(len, stored.values())), 619)
        for row in rows(HOME / "results/summary.tsv"):
            group = stored[row["case"], row["root"]]
            self.assertEqual(len(group), int(row["windows"]))
            for field in ("allows_0", "allows_1", "allows_2", "only_2"):
                self.assertEqual(spans(group, field, True), row["all_" + field])
                self.assertEqual(spans(group, field, False), row["some_" + field])

    def test_saved_fronts(self):
        hist = defaultdict(dict)
        for r in rows(HOME / "results/fronts.tsv.gz"):
            points = tuple(tuple(map(int, v.split(","))) for v in r["front"].split("|"))
            hist[r["case"], r["root"]][points] = int(r["trees"])
        self.assertEqual(sum(map(len, hist.values())), 48732)
        expected = list(rows(HOME / "results/windows.tsv.gz"))
        found = [
            {k: str(v) for k, v in r.items()}
            for key, data in hist.items()
            for r in windows(*key, data)
        ]
        self.assertEqual(found, expected)

    def test_real_endpoint(self):
        x = list(rows(HOME / "results/summary.tsv"))
        self.assertEqual([r["all_only_2"] for r in x if r["root"] == "1"], ["-", "(1,3)", "(2,3)"])
        self.assertEqual(
            [r["all_allows_1"] for r in x if r["root"] == "0"], ["[16,inf)", "[15,inf)", "[16,inf)"]
        )
