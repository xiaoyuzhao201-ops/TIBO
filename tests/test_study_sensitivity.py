"""G41 replacements, joint assignments and exact historical comparisons."""

import unittest
from collections import Counter

from tibo.ledger import Ledger
from tibo.study_release import CONSTRAINTS, EXPECTED, SENSITIVITY


class AlternativePanels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=SENSITIVITY)

    def test_release_and_access(self):
        d = self.ledger.doc
        self.assertEqual(d["researchBundles"][0]["parent"]["digest"], EXPECTED[CONSTRAINTS])
        self.assertEqual(
            (len(d["studyPlans"]), len(d["classifications"]), len(d["memberSets"])),
            (29, 124, 36498),
        )
        self.assertEqual(len(d["branchDecisions"]), 11764)
        self.assertFalse(d["events"])
        views = [r for r in d["classifications"] if r["study"] == "plan.g41"]
        self.assertEqual(len(views), 25)
        self.assertTrue(
            all(r["topology"] == "file.g41.views" and r["terminals"] == 22005 for r in views)
        )
        self.assertEqual(len({(r["window"], r["layer"]) for r in views}), 25)
        for panel, conflicts in (
            ("z24-retained", 50),
            ("z24-contracted", 26),
            ("z24-raw", 41),
            ("onekp-uncontracted", 19),
            ("chen-contracted", 19),
        ):
            with self.assertRaisesRegex(ValueError, f"infeasible with {conflicts} conflicts"):
                self.ledger.tree(f"g41.{panel}.working.split")
        for name in (
            "g41.g40.strict.split",
            "g41joint.strict.split",
            "g41.z24-raw.strict.split.witness",
        ):
            with self.assertRaises(ValueError):
                self.ledger.tree(name)

    def test_earlier_group_remains_an_endpoint_after_loss(self):
        for node, panel, side, low, high, ways in (
            ("i10-n00145", "chen-contracted", "low", "7", "9", "4"),
            ("i10-n27057", "z24-contracted", "high", "27", "28", "2"),
        ):
            history = self.ledger.row("g41.history", ("strict", "split", node))["row"]
            self.assertEqual(history["lost_to_" + side], panel)
            self.assertEqual((history["always_same"], history["displayed"]), ("0", "1"))
            item = self.ledger.query(node, view=f"g41.{panel}.strict.split")
            self.assertEqual(
                (item["state"], item["reason"]), ("not_displayed", "no_unique_extension")
            )
            self.assertNotIn("plan.g41joint", item["followup"])
            (row,) = item["followup"]["plan.g41"]["conditions"]
            self.assertEqual((row["state"], row["marginal"]["ways_after"]), ("multiple", ways))
            self.assertEqual((row["bounds"]["min_units"], row["bounds"]["max_units"]), (low, high))
            self.assertEqual(row["bounds"][side], history["id"])

    def test_old_displays_and_replacement_stability_are_different(self):
        summary = self.ledger.row("g41.overlap", ("strict", "split"))["row"]
        self.assertEqual(
            [
                summary[k]
                for k in (
                    "base_new",
                    "stable",
                    "displayed",
                    "both",
                    "displayed_only",
                    "stable_only",
                )
            ],
            ["387", "382", "382", "377", "5", "5"],
        )
        node = "i10-n01283"
        history = self.ledger.row("g41.history", ("strict", "split", node))["row"]
        self.assertEqual(
            (history["displayed"], history["always_same"], history["views"]), ("0", "1", "")
        )
        item = self.ledger.query(node, view="g41.z24-raw.strict.split", members=True)
        self.assertEqual(
            (item["state"], item["terminals"], len(item["records"])), ("displayed", 6, 8)
        )
        self.assertEqual(item["records"], self.ledger.index[history["id"]]["records"])
        (row,) = item["followup"]["plan.g41"]["conditions"]
        self.assertEqual(row["bounds"]["low"], history["id"])
        self.assertEqual(row["marginal"]["ways_after"], "1")
        self.assertEqual(row["bounds"]["low"], row["bounds"]["high"])

    def test_joint_is_an_evidence_table_only(self):
        node = "i10-n25817"
        extra = self.ledger.query(node)["followup"]
        rows = extra["plan.g41"]["conditions"]
        self.assertEqual(len(rows), 36)
        missing = [r for r in rows if r["state"] == "infeasible"]
        self.assertEqual(len(missing), 6)
        self.assertFalse(any(set(r) & {"view", "bounds", "marginal"} for r in missing))
        difference = next(
            r
            for r in extra["plan.g41joint"]["residual"]
            if r["layer"] == "strict" and r["policy"] == "split"
        )
        self.assertEqual((difference["action"], difference["forced"]), ("in", "z24-retained"))
        self.assertEqual((difference["subset_ways"], difference["joint_ways"]), ("6", "4"))
        self.assertEqual(difference["subset_high"], difference["joint_high"])
        self.assertNotEqual(difference["subset_low"], difference["joint_low"])
        item = self.ledger.query(difference["subset_low"], members=True)
        self.assertIn(difference, item["followup"]["plan.g41joint"]["residual"])
        table = self.ledger.row("g41.joint", ("working", "split"))["row"]
        self.assertEqual((table["feasible_panels"], table["joint_unique"]), ("0", ""))

    def test_nonempty_subsets_and_pairwise_controls(self):
        tags = Counter()
        for row in self.ledger.rows("g41.subsets"):
            mask = int(row["mask"])
            tags[row["layer"], row["policy"]] += 1
            self.assertEqual(row["all_unique"], str(int(mask & 24 == 24)))
            self.assertEqual(row["all_variables"], str(int(mask & 26 == 26)))
            self.assertEqual(row["all_requests"], str(int(mask & 26 == 26)))
        self.assertEqual((len(tags), set(tags.values())), (5, {63}))
        pairs = Counter(
            (r["first_with_second_groups"], r["second_with_first_groups"], r["simultaneous"])
            for r in self.ledger.rows("g41.compatibility")
        )
        self.assertEqual(pairs, {("1", "1", "1"): 75, ("", "", ""): 15})
        a, b = [self.ledger.row("g41.subsets", ("strict", "split", k))["row"] for k in ("24", "26")]
        self.assertEqual((a["requests"], a["forced"], a["new_unique"]), ("40108", "40903", "427"))
        self.assertEqual((b["requests"], b["forced"], b["new_unique"]), ("40118", "40909", "427"))

    def test_conflict_sources_follow_the_selected_treatment(self):
        block = "b49855e3ed099d2c17476"
        keys = (
            "z24-retained",
            "working",
            "split",
            "i10-n00468",
            block,
            "out",
            "i10-n00496",
            block,
            "in",
        )
        data = self.ledger.query("g41.results.paths", where=keys, sources=True)
        self.assertEqual({r["action"] for r in data["direct"]}, {"in", "out"})
        self.assertIn("z24-retained", {r["panel"] for r in data["direct"]})
        self.assertNotIn("z24-loci", {r["panel"] for r in data["direct"]})
        self.assertTrue(
            {"lit16.g41", "lit16.g40", "lit16.z24"} <= {r["id"] for r in data["sources"]}
        )
