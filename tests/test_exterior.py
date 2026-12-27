"""Unit tests on synthetic topologies and regressions on the G25 edition."""

import contextlib
import io
import unittest

from tibo.exterior import (
    G25,
    Layers,
    Queries,
    combined,
    edition,
    find,
    listed,
    partition,
    select,
    shape,
    split_exterior,
    summary_subset,
)


class Exterior(unittest.TestCase):
    def test_whole_first_visible_layer(self):
        tree = Layers(
            [
                ("root", "", 0),
                ("ab", "root", 0),
                ("a", "ab", 1),
                ("b", "ab", 2),
                ("c", "root", 4),
                ("d", "root", 8),
                ("e", "root", 0),
            ]
        )
        self.assertEqual(tree.nearest("a", 14), ("ab", 2))
        self.assertEqual(tree.nearest("a", 12), ("root", 12))
        self.assertEqual(tree.nearest("ab", 0), ("", 0))
        self.assertEqual(tree.nearest("e", 15), ("root", 15))
        self.assertRaises(ValueError, tree.nearest, "ab", 3)
        self.assertRaises(ValueError, tree.nearest, "b", 32)
        self.assertRaises(ValueError, Layers, [("root", "", 0), ("a", "root", 2), ("a", "root", 1)])

    def test_directed_queries_and_compact_d(self):
        q = Queries()
        key = ("nuclear", "same_unit")
        self.assertEqual(partition(67, 5, 63), (1, 2, 4, 56))
        self.assertEqual(listed(1 | 128 | 2048 | 65536), "1,8,12,17")

        def add(ext):
            return q.add(key, 63, (1, 2, 4), ext)

        small, large = add(8), add(48)
        self.assertNotEqual(small, large)
        self.assertEqual(add(8), small)
        self.assertEqual([(r["mode"], r["d"]) for r in q.matrix], [("include", "4"), ("exclude", "4")])
        self.assertNotEqual(add(0), add(56))
        self.assertNotEqual(small, q.add(key, 63, (2, 1, 4), 8))
        self.assertNotEqual(small, q.add(("nuclear", "literal_runs"), 63, (1, 2, 4), 8))
        for wrong in (3, 64):
            self.assertRaises(ValueError, add, wrong)
        self.assertRaises(ValueError, q.add, key, 63, (1, 3, 4), 8)

    def test_overlap(self):
        for x, y, out in [
            (0, 0, "both_empty"),
            (0, 1, "empty_a"),
            (2, 0, "empty_b"),
            (7, 7, "unchanged"),
            (3, 3, "same"),
            (2, 1, "disjoint"),
            (3, 1, "nested"),
            (5, 6, "partial"),
        ]:
            self.assertEqual(shape(x, y, 7), out)
        full = (2, 1, 1, 4, 2, 2, 2, 2)
        a = (2, 1, 1, 2, 2, 2, 0, 0)
        b = (2, 1, 1, 2, 0, 2, 2, 0)
        both = (2, 1, 1, 1, 0, 2, 0, 0)
        self.assertEqual(
            split_exterior(full, a, b, both),
            ((2, 1, 1, 1, 2, 0, 0, 0), (2, 1, 1, 1, 0, 0, 2, 0), (2, 1, 1, 1, 0, 0, 0, 2)),
        )
        for bad in ((1, 2, 1, 1, 0, 2, 0, 0), (2, 1, 1, 1, 1, 1, 0, 0), (2, 1, 1, 1, 0, 0, 0, 0)):
            self.assertRaises(ValueError, split_exterior, full, a, b, bad)
        self.assertRaises(ValueError, split_exterior, a, a, b, both)

    def test_masked_parity_and_missing(self):
        yes = (1, 1, 1, 1, 1, 0, 0, 0)
        no = (1, 1, 1, 1, 0, 1, 0, 0)
        data = [yes, no, yes, no, yes, no]
        r = summary_subset(data, [0, 2, 4])
        self.assertEqual((r["n0"], r["half0"], r["n1"], r["half1"]), (3, "xz", 0, "missing"))
        self.assertEqual(r["xy"], "0")
        self.assertEqual(summary_subset(data, [])["xy"], "")
        self.assertRaises(ValueError, summary_subset, [(1, 1, 1, 0, 0, 0, 0, 0)], [0])

    def test_layers_separate_no_test_and_absence(self):
        self.assertEqual(combined([]), "not_tested")
        self.assertEqual(combined(["unresolved", "supports"]), "open")
        self.assertEqual(combined(["unavailable", "counter"]), "counter")
        self.assertEqual(combined(["unavailable", "insufficient"]), "unavailable")
        before = {
            "working": "1",
            "strict": "1",
            "node": "a",
            "id": "b",
            "kew": "crossed",
            "other_cross": "0",
            "g11": "",
            "g11_pass": "",
        }
        raw = {
            "context": "toy",
            "origin": "g24",
            "base": "supports",
            "first": "supports",
            "second": "supports",
            "contrast": 1,
            "main": "supports",
            "fresh": "supports",
            "common_loci": "supports",
        }
        self.assertEqual(select(before, [])["main"], "not_tested")
        for vote, work, strict in [
            ("counter", 0, 0),
            ("unavailable", 1, 0),
            ("insufficient", 1, 0),
            ("open", 1, 0),
            ("supports", 1, 1),
        ]:
            r = select(before, [dict(raw, main=vote)])
            self.assertEqual((r["working"], r["strict"]), (work, strict))
        self.assertFalse(select(dict(before, strict="0"), [raw])["strict"])
        self.assertRaises(ValueError, select, before, [dict(raw, base="counter")])


class PublishedEdition(unittest.TestCase):
    def test_archives(self):
        with contextlib.redirect_stdout(io.StringIO()):
            edition(G25)
        # A fresh search on the projected tree must not backfill missing neighbours.
        record = find(G25, "i10-n06073", "k4-n06713", "literal_runs")
        self.assertEqual(len(record["contexts"]), 1)
        self.assertEqual(record["decision"]["strict"], "0")
        self.assertEqual(record["decision"]["main"], "unavailable")
        self.assertEqual(record["decision"]["fresh"], "supports")
        self.assertEqual(len(record["controls"]), 16)
        self.assertEqual(find(G25, "tbc907456a153d68477a78d")["decision"]["strict"], "1")
        self.assertRaises(ValueError, find, G25, "i10-n12370", "k4-n06713")


if __name__ == "__main__":
    unittest.main()
