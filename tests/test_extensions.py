"""Small direct tests for the expression of groups on complete partitions."""

import unittest
from itertools import combinations, product
from types import SimpleNamespace

from tibo.bridge import trace
from tibo.extensions import Bound, Context, Target, choose_blocks, decimal
from tibo.registry import Registration, Registry, hierarchy
from tibo.systematics.compare import signature
from tibo.systematics.tree import Index


def tiny(anchors, extras, target_groups, existing_groups):
    """All characters are synthetic single-record units."""
    reg = Registration(
        "a",
        (
            {"record": c, "study": "kew4" if c in anchors else "other", "a": "tbu" + signature([c])}
            for c in anchors + extras
        ),
    )
    groups = {k: frozenset(k) for k in existing_groups}
    db = SimpleNamespace(registration=lambda _: reg, groups=groups, views={"v": list(groups)})
    target = Target(Index(hierarchy("root", list(anchors), {k: set(k) for k in target_groups})))
    return Context(db, "v", target)


class Counts(unittest.TestCase):
    def test_decimal(self):
        self.assertEqual(decimal(10**9511 + 301), "1" + "0" * 9508 + "301")
        self.assertRaises(ValueError, decimal, -1)
        self.assertRaises(ValueError, Bound, "a", "b", 5, 4, 2, 1)
        self.assertRaises(ValueError, Bound, "a", "b", 0, 4, 1, 1)

    def test_gate_by_assignment(self):
        for dependents in [[], [(5, 2)], [(5, 2), (3, 1), (7, 5)]]:
            for free, e in product(range(3), range(5)):
                expected = 0
                for colors in product(range(len(dependents) + free), repeat=e):
                    n = 1
                    for i, (total, blocked) in enumerate(dependents):
                        n *= blocked if i in colors else total
                    expected += n
                self.assertEqual(choose_blocks(free, e, dependents), expected)

    def test_disjoint_assignments(self):
        ctx = tiny("abcd", "xy", ["ab", "cd"], [])
        result = ctx.condition("projected")
        self.assertEqual(result.bounds["ab"].ways, 4)
        self.assertEqual(result.count(), 9)
        self.assertEqual(result.colliding_maxima()[0], 1)
        tree, added = ctx.consensus(result)
        self.assertFalse(added)
        self.assertEqual(len(tree.children[tree.root]), 6)
        ctx = tiny("abcd", "xy", ["ab", "cd"], ["xy"])
        result = ctx.condition("projected")
        self.assertEqual(result.count(), 3)
        self.assertEqual(result.details("ab")[1], [0, 2])

    def test_levels_and_old_options(self):
        ctx = tiny("abc", "wxyz", ["ab"], ["aw", "xy", "abwxy"])
        response = trace("ab", ctx, "projected", True)
        self.assertFalse(response["unique"])
        self.assertEqual(response["ways"], "3")
        self.assertEqual(response["possible_extra_counts"], [1, 3, 4])
        self.assertEqual(response["old_displays"], ["abwxy"])
        self.assertEqual(response["minimum"]["record_ids"], list("abw"))
        self.assertEqual(response["maximum"]["record_ids"], sorted("abwxyz"))
        ctx = tiny("abc", "xyz", ["ab"], ["ab", "abx", "abxy"])
        self.assertEqual(len(trace("ab", ctx, "projected")["old_displays"]), 3)
        self.assertEqual(ctx.condition("projected").count(), 4)

    def test_projection_and_conflict(self):
        ctx = tiny("abcd", "x", ["ab"], ["ac", "abc"])
        self.assertEqual(ctx.assess["ac"][0], "crossing")
        self.assertEqual(ctx.assess["abc"][0], "compatible")
        self.assertFalse(trace("ac", ctx, "compatible")["kept"])
        self.assertTrue(trace("abc", ctx, "compatible")["kept"])
        self.assertEqual(ctx.condition("compatible").bounds["ab"].ways, 1)
        self.assertEqual(trace("ab", ctx, "projected")["full_tree"], "partial_only")

    def test_nested_and_disjoint_joint_choices(self):
        def ok(g, h):
            return g <= h or h <= g or g.isdisjoint(h)

        anchors, extras = "abcdef", "wxyz"
        targets = ["ab", "cd", "abcd", "ef"]
        for history in [
            ["abx", "cdw"],
            ["abx", "abxy"],
            ["ab", "cdw", "efx", "abcdwz"],
            ["abw", "xy", "abcdwxy"],
        ]:
            ctx = tiny(anchors, extras, targets, history)
            condition = ctx.condition("projected")
            choices = []
            for k in targets:
                sets = [
                    set(k + "".join(s)) for i in range(len(extras) + 1) for s in combinations(extras, i)
                ]
                valid = [s for s in sets if all(ok(s, set(g)) for g in history)]
                choices.append(valid)
                self.assertEqual(len(valid), condition.bounds[k].ways)
            total = sum(all(ok(a, b) for a, b in combinations(batch, 2)) for batch in product(*choices))
            self.assertEqual(condition.count(), total)

    def test_history_is_not_support_for_full_material(self):
        db = Registry()
        ctx = Context(db, "expanded_joint", Target.load("working"))
        a = trace("i10-n00011", ctx, "projected", True)
        b = trace("i10-n00025", ctx, "projected", True)
        self.assertEqual(a["ways"], "512")
        self.assertTrue(set(a["anchor_records"]).isdisjoint(b["anchor_records"]))
        self.assertIn("tbu101e6829e7b513ad07de", set(a["optional_units"]) & set(b["optional_units"]))
        self.assertTrue(set(a["minimum"]["record_ids"]).isdisjoint(b["minimum"]["record_ids"]))
        g = trace("i10-n14108", ctx, "projected", True)
        self.assertEqual(g["full_tree"], "forced")
        self.assertEqual(g["minimum"], g["maximum"])
        self.assertEqual(trace(g["minimum"]["id"], ctx, "projected")["id"], g["id"])
        self.assertRaises(ValueError, trace, "i10-nothing", ctx, "projected")


if __name__ == "__main__":
    unittest.main()
