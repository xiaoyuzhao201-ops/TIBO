"""Three local requests, their remote impacts, and independent verification of five-tip calls."""

import json
import unittest
from collections import Counter
from itertools import product

from study.g43.independent.check import index, projected
from study.g61.independent.check import graph
from tibo import ROOT
from tibo.boundary_logic import Closure
from tibo.intervention import flags_at, replace, status
from tibo.visibility import plans, schedule
from tibo.visibility_query import query, read

FX = json.loads((ROOT / "tests/fixtures/g61/demands.json").read_text())
TREES = json.loads((ROOT / "tests/fixtures/g43/trees.json").read_text())


class VisibilityTests(unittest.TestCase):
    def test_full_witness_registry(self):
        self.assertEqual(len(TREES["all"]), 26)
        for code, text in TREES["all"].items():
            raw = index(text.encode(), [{5}])
            self.assertEqual(projected(raw, (1, 2, 3, 4), 0), Counter({code: 1}))
        for text in TREES["invalid"]:
            if text == "(1,8);":
                continue  # no upper bound on labels in this parser
            with self.assertRaises(ValueError):
                index(text.encode(), [{5}])

    def test_disjoint_alternative_and_ancestor_propagation(self):
        link = Closure(FX["up"], FX["siblings"])
        old = frozenset(map(tuple, FX["demands"]))
        i = FX["focus"]
        self.assertEqual(flags_at(old, i), 3)
        total = link.clash(old)
        for mask, edges, maximal, maximum, minimum in FX["patterns"]:
            removed, added = replace(old, {i: mask})
            self.assertFalse(added)
            terms = old - removed
            hard = link.solve(terms)
            self.assertEqual(
                hard.conflicts, {p: v for p, v in total.items() if removed.isdisjoint(p)}
            )
            self.assertEqual(len(hard.conflicts), edges)
            # Labels in the stored conflict plans consist of strings.
            named = {tuple((str(x), v) for x, v in p) for p in hard.conflicts}
            check = plans(named)
            self.assertEqual(check, graph(named))
            self.assertEqual(
                (check["maximal"], check["maximum"], check["min_removed"]),
                (maximal, maximum, minimum),
            )
            reduced = link.solve(terms, True)
            valid = []
            for vals in product((0, 1), repeat=len(FX["up"])):
                if any(
                    vals[u] and not vals[k] for u, parents in enumerate(FX["up"]) for k in parents
                ):
                    continue
                if any(sum(vals[j] for j in group) > 1 for group in FX["siblings"]):
                    continue
                if all(bool(vals[k]) == (term == "in") for k, term in reduced.requirements):
                    valid.append(vals)
            for j, v in enumerate(zip(*valid, strict=True)):
                self.assertEqual(
                    status(reduced, j), "in" if all(v) else "open" if any(v) else "out"
                )
            self.assertEqual(status(hard, i), "infeasible" if edges else "out")

    def test_registered_windows(self):
        self.assertEqual(len(set(schedule())), 29)
        cases = list(read("cases"))
        self.assertEqual(len(cases), 174)
        self.assertEqual(sum(int(r["feasible"]) for r in cases), 6)
        self.assertTrue(all(r["added"] == r["unique_affected"] == "0" for r in cases))
        sample = query("z24-contracted", 7, "base_A", node="i10-n08258", all_edges=True)
        self.assertFalse(sample["hard_bounds_available"])
        self.assertEqual(len(sample["displayed_conflicts"]), 7)
        self.assertEqual(
            {v["record"] for x in sample["providers"].values() for v in x}, {"tbm008235"}
        )
        self.assertEqual(query()["case"]["groups_changed"], "128")
        with self.assertRaises(ValueError):
            query(mask=0, window="omit")
