"""Coverage, exact sets and negative cases for the public registry."""

import csv
import unittest

from tibo.registry import Registry, hierarchy
from tools.registry_comparison import compare


class RegistryChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        previous = csv.field_size_limit()
        cls.db = Registry()
        assert csv.field_size_limit() == previous

    def test_cut_unit_is_not_a_collapsed_relationship(self):
        view = "expanded_joint"
        a = self.db.find("tbg9f8b819266e52e639995", view)["views"][view]
        self.assertEqual(a["status"], "split_unit")
        self.assertEqual(a["outside"], ["tbm003815"])
        b = self.db.find("tbg2b7a1e5b8862aa41a4a1", view)["views"][view]
        self.assertEqual((b["status"], b["extra_units"]), ("compatible", 2334))
        gaps = [r for r in compare(self.db, "joint", "expanded") if r["status"] == "crossing"]
        self.assertEqual(len(gaps), 6)
        for row in gaps:
            self.assertEqual(len({row[k] for k in ("intersection", "target_only", "other_only")}), 3)

    def test_old_anchor_is_not_full_set(self):
        a, b = (self.db.groups[k] for k in ("tbg21e38196eac0d33512b5", "tbgbc486f0323d6762204b2"))
        self.assertEqual(a & self.db.anchors, b & self.db.anchors)
        self.assertEqual(a ^ b, {"tbm001784"})
        r = self.db.find("k4-s04369")
        self.assertEqual(r["query"], "tbm019281")
        self.assertEqual(len(r["registration"]["previous"][0]["records"]), 2)
        self.assertEqual(len(r["registration"]["expanded"][0]["records"]), 1)
        self.assertRaises(ValueError, self.db.find, "Chimonanthus salicifolius")

    def test_not_a_tree(self):
        for pairs in (({1, 2}, {2, 3}), ({1, 2}, {1, 2})):
            with self.assertRaises(ValueError):
                list(hierarchy("root", {1, 2, 3}, {"a": pairs[0], "b": pairs[1]}))


if __name__ == "__main__":
    unittest.main()
