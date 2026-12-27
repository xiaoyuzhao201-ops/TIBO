"""Checks for full sets that work under several registration and tree conditions."""

import unittest
from itertools import combinations
from types import SimpleNamespace

from tibo.common import ARCHIVE, Blocks, solve
from tibo.placements import Positions, filter_intervals
from tibo.shared import verify_path
from tibo.systematics import rows


class Intervals(unittest.TestCase):
    def test_projected_comparability(self):
        for n in range(1, 5):
            all_bits = range(1 << n)
            for block in all_bits:
                p = Blocks(n, [block] if block else [])
                for a, b in combinations(all_bits, 2):
                    low, high = a & b, a | b
                    expected = {
                        x
                        for x in all_bits
                        if not low & ~x
                        and not x & ~high
                        and x & block in (0, block)
                        and all(not x & ~y or not y & ~x for y in (a, b))
                    }
                    answer = solve(p, low, high, {"a": a, "b": b})
                    actual = {p.unpack(i) for i in range(p.all + 1) if answer.accepts(i)}
                    self.assertEqual(actual, expected)
                    self.assertEqual(answer.ways, len(expected))
                    self.assertEqual(len(answer.shown), len({a, b} & expected))

    def test_filter_shared_endpoint(self):
        a, b, c = map(frozenset, ("", "a", "abc"))
        self.assertEqual(filter_intervals([(a, b), (b, c)], set(), set())[1], 5)
        self.assertEqual(filter_intervals([(a, b), (b, c)], b, {"b", "c"}), ([(b, b)], 1))
        self.assertEqual(filter_intervals([(a, b), (b, c)], b, b), ([], 0))
        with self.assertRaisesRegex(ValueError, "overlapping"):
            filter_intervals([(a, c), (b, c)], set(), set())

    def test_projection_failures(self):
        # A required endpoint cuts an indivisible component.
        answer = solve(Blocks(3, [3]), 1, 5, {})
        self.assertEqual(answer.ways, 0)
        self.assertTrue(answer.failed)
        with self.assertRaises(ValueError):
            answer.ends()

    def test_independent_refutation(self):
        db = SimpleNamespace(
            records={"a", "b", "c"},
            anchors={"a", "b"},
            groups={"e": {"a", "b"}},
            registrations={"r": SimpleNamespace(unit={"a": "u", "c": "u"})},
        )
        scene = SimpleNamespace(
            h=SimpleNamespace(groups={"k": {"a"}}, source={"k": "i"}),
            u=SimpleNamespace(db=db),
            regs=["r"],
            views=["v"],
            policy="p",
            a=SimpleNamespace(kept={("p", "v"): {"e"}}),
        )
        proof = [
            dict(
                node="i",
                target="k",
                step=str(i),
                hops="1",
                origin=s,
                reference=f,
                rule=how,
                **{"from": x, "to": y},
            )
            for i, (s, f, how, x, y) in enumerate(
                [
                    ("target", "k", "anchor_in", "a", "a"),
                    ("r", "u", "unit", "a", "c"),
                    ("v", "e", "larger", "c", "c"),
                ]
            )
        ]
        verify_path(scene, "k", proof)
        db.groups["e"].add("c")
        with self.assertRaisesRegex(ValueError, "invalid"):
            verify_path(scene, "k", proof)
        with self.assertRaisesRegex(ValueError, "broken"):
            verify_path(scene, "k", proof[:1] + proof[2:])


class FullMembership(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.w = Positions("working")
        cls.s = Positions("strict")

    def test_exception_restoration_and_no_expression(self):
        code = "i10-n28663"
        self.assertEqual(self.w.inspect(code)["status"], "none")
        self.assertEqual(self.s.inspect(code)["ways"], "1")
        for p in (self.w, self.s):
            self.assertEqual(p.inspect("i10-n40515")["proof"][1]["to"], "tbm005925")
            self.assertEqual(p.inspect("i10-n40169")["minimum"]["id"], "tbgf2851e2373369dfb6796")
            self.assertEqual(p.inspect("k4-s04369"), p.inspect("s31858"))
        self.assertEqual(self.w.inspect("i10-n24915")["historical_solutions"], [])
        with self.assertRaisesRegex(ValueError, "no target"):
            self.s.inspect("i10-n35504")

    def test_records_whole_blocks(self):
        p = self.w
        node = "i10-n00011"
        self.assertEqual(p.inspect(node)["ways"], "64")
        self.assertEqual(p.inspect(node, ["tbm001115"])["filtered_ways"], "32")
        self.assertEqual(
            p.inspect(node, ["tbm001115"], ["tbuaeb0eb7520532597c069"])["filtered_ways"], "0"
        )
        self.assertEqual(p.inspect(node, ["tbm014923"])["filtered_ways"], "0")
        self.assertEqual(p.inspect(node, exclude=["tbm014917"])["filtered_ways"], "0")
        self.assertEqual(p.inspect(node, ["s05289"])["filtered_ways"], "32")
        with self.assertRaisesRegex(ValueError, "expected"):
            p.inspect(node, ["missing"])

    def test_multistep(self):
        node = "i10-n10386"
        r = self.w.inspect(node, members=True)
        a, b, c = [span["options"][0][0] for span in r["intervals"][1:]]
        self.assertEqual(r["ways"], "4")
        self.assertEqual(self.w.inspect(node, [c], [a])["filtered_ways"], "0")
        self.assertEqual(self.w.inspect(node, [a], [b])["filtered_ways"], "1")
        self.assertEqual(self.w.inspect(node, [b])["filtered_ways"], "2")

    def test_simultaneous_answers(self):
        self.assertTrue(self.s.joint([])["compatible"])
        for filename, ok in [("possible", True), ("conflicting", False)]:
            r = self.w.joint(
                [(x["target"], x["action"], x["member"]) for x in rows(ARCHIVE / (filename + ".tsv"))],
                True,
            )
            self.assertEqual(r["compatible"], ok)
            if ok:
                self.assertEqual(r["changed_minima"], 3)
                self.assertEqual(
                    [v["node"] for v in r["selections"] if "tbm001115" in v["minimum"]["record_ids"]],
                    ["i10-n00004", "i10-n00010", "i10-n00011"],
                )
            else:
                self.assertIn("tbu101e6829e7b513ad07de", r["units"])
        self.assertEqual(
            self.w.joint(
                [("i10-n00011", "include", "tbm001115"), ("i10-n00010", "exclude", "tbm001115")]
            )["reason"],
            "no_allowed_interval",
        )
        self.assertEqual(self.w.joint([("i10-n00011", "exclude", "tbm014916")])["reason"], "anchor")
        self.assertEqual(
            self.w.joint([("i10-n28663", "exclude", "tbm001115")])["reason"], "no_common_expression"
        )

    def test_smallest_possible_containers(self):
        r = self.w.inspect("tbm001115", members=True)["all_feasible_targets"]
        self.assertFalse(r["outside_all"])
        self.assertEqual(len(r["smallest"]), 15)
        self.assertIn("i10-n00011", r["smallest"])
        self.assertIn("i10-n00025", r["smallest"])


if __name__ == "__main__":
    unittest.main()
