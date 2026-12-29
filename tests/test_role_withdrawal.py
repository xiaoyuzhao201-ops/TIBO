"""Check G69 on archived cases, including a nontrivial control cohort."""

import unittest
from collections import Counter
from math import prod

from tibo.joint_withdrawal import inputs
from tibo.role_query import Query, label
from tibo.role_withdrawal import Axis, degrees, group_weights, weight
from tibo.role_witness import pairs


class Withdrawals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.query = Query()

    def test_actual_controls(self):
        rows = list(inputs(69, "roles.tsv.gz"))
        for layer in ("working", "strict"):
            counts = Counter(r["panel"] for r in rows if r["layer"] == layer)
            self.assertEqual(list(counts.values()), [8125, 384, 57])
            self.assertEqual(prod(counts.values()), 177840000)
            self.assertEqual(
                len([r for r in rows if r["layer"] == layer and not r["anchor"]]), 3
            )
            inert = next(
                r
                for r in rows
                if r["index"] == "0"
                and r["anchor"]
                and r["layer"] == layer
                and r["panel"] == "z24-loci"
            )
            node = "i10-n00092" if layer == "strict" else "i10-n00156"
            self.assertEqual(self.query.get(layer, node)["withdrawals"], [])
            self.assertEqual(
                self.query.get(layer, node, inert["kew"])["withdrawals"][0]["record"],
                inert["record"],
            )
            self.assertEqual(
                self.query.get(layer, node, inert["kew"]),
                self.query.get(layer, node, inert["anchor"]),
            )

    def test_layer_and_diagnostic(self):
        strict = self.query.get("strict", "i10-n00092", "tbm015165")
        self.assertEqual(
            (
                strict["hard_feasible"],
                strict["hard_membership"],
                strict["deferred_membership"],
            ),
            (False, None, "same"),
        )
        working = self.query.get("working", "i10-n00156", "tbm014987", chen="tbm014988")
        self.assertEqual(
            (
                working["hard_feasible"],
                working["hard_membership"],
                working["deferred_membership"],
            ),
            (False, None, "lost"),
        )
        for panel in ("onekp", "chen"):
            with self.assertRaises(ValueError):
                self.query.get("strict", "i10-n00092", **{panel: "tbm000000"})
        with self.assertRaises(ValueError):
            self.query.get("strict", "i10-n00000")
        with self.assertRaises(ValueError):
            label(2, 2, 1)

    def test_profiles(self):
        for layer, expected in [
            ("working", (63, 110, 1, 0)),
            ("strict", (122, 262, 3, 177818112)),
        ]:
            entries = [r for r in inputs(69, "groups.tsv") if r["layer"] == layer]
            bins = Counter(r["min_axes"] for r in entries)
            hard = sum(
                int(r["hard"]) for r in inputs(69, "summary.tsv") if r["layer"] == layer
            )
            self.assertEqual((bins[""], bins["1"], bins["2"], hard), expected)
            self.assertTrue(all(r["g54"] == r["same"] for r in entries))
            self.assertEqual(
                sum(int(r["g49"]) * int(r["same"]) for r in entries),
                63 if layer == "working" else 121,
            )

    def test_minimal_pairs(self):
        self.assertEqual(len(list(pairs())), 8)
        states = list(inputs(69, "states.tsv.gz", "witness"))
        self.assertEqual(len(states), 32)
        for r in states:
            args = [
                r[k] if int(r["step"]) & (1 << i) else ""
                for i, k in enumerate(("z24", "onekp", "chen"))
            ]
            v = self.query.get(r["layer"], r["node"], *args)
            value = "lost" if r["mask"] == r["step"] else "same"
            self.assertEqual(
                v["hard_membership"]
                if v["hard_feasible"]
                else v["deferred_membership"],
                value,
            )
            self.assertEqual(v["hard_feasible"], r["conflicts"] == "0")
            self.assertEqual(r["ways"] != "1", value == "lost")
            if r["node"] == "i10-n00092" and value == "lost":
                self.assertEqual(
                    [r[k] for k in ("ways", "min_units", "max_units")],
                    ["2", "32", "34"],
                )
        votes = list(inputs(69, "votes.tsv.gz", "witness"))
        self.assertEqual(len(votes), 20)
        self.assertTrue(
            all(r["after"] == "missing" and r["after_n"] == "0" for r in votes)
        )

    def test_aggregates(self):
        rows = list(inputs(69, "roles.tsv.gz"))
        axes = []
        for p in ("z24-loci", "onekp-loci"):
            subset = {
                r["kew"]: r["index"]
                for r in rows
                if r["panel"] == p and r["layer"] == "strict" and r["kew"]
            }
            axes.append(
                Axis.build(p, subset, {k: (v,) for k, v in subset.items() if int(v)})
            )
        size = prod(len(a.members) for a in axes)
        full = (1 << size) - 1
        self.assertEqual(
            [weight(group_weights(*axes, m), full) for m in range(4)],
            [1, 8124, 383, 3111492],
        )
        masks = [
            int(r["hard_mask"], 16)
            for r in inputs(69, "compatibility.tsv.gz")
            if r["layer"] == "strict"
        ]
        n = len(axes[0].members)
        self.assertEqual(
            degrees(masks, (1 << n) - 1, (1 << n) - 1),
            {i: sum((mask >> i) & 1 for mask in masks) for i in range(n)},
        )


if __name__ == "__main__":
    unittest.main()
