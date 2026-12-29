from collections import defaultdict
from unittest import TestCase

from tibo.marine_removals import HOME, intersection, rows


class MarineRemovals(TestCase):
    def test_leave_one_out(self):
        data = {(r["source"], r["case"]): r for r in rows(HOME / "results/summary.tsv")}
        self.assertEqual(len(data), 31)
        self.assertEqual(data["p21", "drop.p21-s0218"]["all_roots_only_2"], "(2,3)")
        self.assertEqual(data["li23", "drop.li23-s32"]["all_roots_only_2"], "-")
        self.assertEqual(data["li23", "drop.li23-s32"]["all_roots_allows_2"], "[3,3]")
        self.assertEqual(data["li23", "counterfactual_Ruppia"]["status"], "counterfactual")
        self.assertEqual(data["li23", "common"]["profile"], data["p21", "common"]["profile"])
        for src in ("p21", "li23"):
            self.assertEqual(data[src, "same_source"]["status"], "untestable")

    def test_root_intersections(self):
        windows = defaultdict(lambda: defaultdict(list))
        for r in rows(HOME / "results/windows.tsv.gz"):
            windows[r["case"]][r["root"]].append(r)
        self.assertEqual(len(windows), 15)
        lookup = {r["profile"]: r for r in rows(HOME / "results/summary.tsv")}
        for tag, data in windows.items():
            self.assertEqual(set(data), {"0", "1", "free"})
            for k in ("allows_2", "only_2"):
                self.assertEqual(intersection(data, k), lookup[tag]["all_roots_" + k])
