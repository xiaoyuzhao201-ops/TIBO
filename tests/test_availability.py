"""Test G31 without the large replay archives."""

import itertools
import json
import unittest
from fractions import Fraction

from tibo.availability import query
from tibo.systematics import rows
from tibo.systematics.tree import Index
from tibo.window_counts import DIRECTIONS, G27, RESULTS, coverage, exact, side_profiles
from tibo.windows import COUNTS, G28, collect


class ExactCoverage(unittest.TestCase):
    def test_direct_removal(self):
        possibilities = ((1, 0, 0, 0), (0, 4, 0, 0), (0, 0, 2, 0), (0, 0, 0, 7), (3, 1, 1, 0))
        for n in range(5):
            for values in itertools.product(possibilities, repeat=n):
                rec, means, low = exact(list(enumerate(values)))
                expected = "missing" if not n else "single" if n == 1 else "mixed"
                for i, k in enumerate(DIRECTIONS):
                    rates = [Fraction(c[i], sum(c)) for c in values]
                    if n:
                        self.assertEqual(means[k], sum(rates) / n)
                    if n > 1 and i != 3:
                        bound = min(sum(rates[:j] + rates[j + 1 :]) / (n - 1) for j in range(n))
                        self.assertEqual(low[k], bound)
                        if bound > Fraction(1, 2):
                            expected = k
                self.assertEqual(rec["vote"], expected)
        self.assertEqual(
            exact([(0, (1, 0, 0, 0)), (2, (1, 0, 0, 0)), (5, (0, 0, 0, 1))])[0]["half0"], "xz"
        )

    def test_threshold(self):
        n = 10**18
        for sign, v in ((-1, "xy"), (0, "mixed"), (1, "xz")):
            series = [(i, (n + sign, n - sign, 0, 0)) for i in range(3)]
            self.assertEqual(exact(series)[0]["vote"], v)
        for data in ([(0, (0, 0, 0, 0))], [(0, (1, -1, 0, 1))]):
            with self.assertRaises(ValueError):
                exact(data)

    def test_no_common(self):
        self.assertEqual(coverage(0, 1, 1), "separate")
        self.assertEqual(coverage(0, 0, 0), "neither")
        with self.assertRaises(ValueError):
            coverage(1, 0, 1)
        m = (1, 0, 1, 1, 0, 0, 0, 0)
        n = (1, 1, 1, 1, 0, 1, 0, 0)
        tables, change, means, _ = side_profiles({True: [m, m], False: [n, n]}, [False] * 2)
        self.assertEqual([tables[w]["vote"] for w in "MSEN"], ["missing", "missing", "xy", "xy"])
        self.assertEqual(means["N"], means["E"])
        self.assertTrue(all(v == "" for v in change.values()))


class Windows(unittest.TestCase):
    def test_ledger(self):
        scope, panels, cover, effects, index = collect()
        self.assertEqual(
            (len(scope.cases), len(panels), len(cover), len(effects)), (2614, 52128, 6516, 13032)
        )
        self.assertEqual(len(index["order"]), 353)
        self.assertEqual(sum(int(r["separate"]) for r in cover.values()), 2505)
        self.assertTrue((COUNTS / "index.json").is_file())

    def test_reversal(self):
        t = "g25-5ab5685cdd375db8686c"
        q = query("i10-n12972", test=t, locus=4527)
        self.assertEqual(q["candidate"]["N"], "counter")
        self.assertEqual(q["tests"][t]["locus"], {"4527": "shared"})
        p = {r["window"]: r for r in q["tests"][t]["panels"] if r["side"] == "right"}
        self.assertEqual([p[w]["vote"] for w in "MSNE"], ["xz", "xz", "xy", "xy"])
        self.assertEqual([int(p[w]["usable"]) for w in "MSNE"], [24, 24, 153, 129])
        self.assertGreater(float(p["N"]["min_xy"]), 0.512)
        with self.assertRaises(ValueError):
            query("i10-n12952", test=t)
        self.assertEqual(query("i10-n00092")["candidate"]["N"], "not_tested")

    def test_views(self):
        book = json.loads((RESULTS / "summary.json").read_text())
        self.assertEqual(book["by_window"]["N"]["strict"]["disputed"], 24)
        expected = {
            "S_working": 11780,
            "N_working": 11764,
            "N_strict": 2788,
            "S_strict": 2795,
            "S_whole_working": 6265,
            "N_whole_working": 6256,
            "S_whole_strict": 1093,
            "N_whole_strict": 1090,
        }
        self.assertEqual({k: v["nonroot"] for k, v in book["trees"].items()}, expected)
        for path in ("working", "strict"):
            for prefix, base in (("_", G27 / "results"), ("_whole_", G28)):
                tree = Index(rows(base / (path + ".tsv.gz")))
                for w in ("S", "N"):
                    q = w + prefix + path
                    new = Index(rows(RESULTS / (q + ".tsv.gz")))
                    self.assertEqual(new.tips, tree.tips)
                    self.assertTrue(all(tree.bounds[k] == v for k, v in new.bounds.items()))
                    self.assertEqual(new.newick(), (RESULTS / (q + ".nwk")).read_text())
        self.assertEqual(
            set(book["trees"]["S_working"]["withdrawn"]) - set(book["trees"]["N_working"]["withdrawn"]),
            {"i10-n37369"},
        )


if __name__ == "__main__":
    unittest.main()
