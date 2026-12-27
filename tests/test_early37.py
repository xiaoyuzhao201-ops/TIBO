"""G37 exact grading, absent data, cross-context separation and contraction."""

import gzip
import json
import unittest
from collections import Counter

from tibo import ROOT
from tibo.early_decisions import (
    BASE,
    GROUPS,
    RESULTS,
    disposition,
    flags,
    run,
)
from tibo.early_members import OUTPUT as MEMBER_OUTPUT
from tibo.early_members import run as members
from tibo.early_profiles import PROFILES, within
from tibo.early_screen import components, example, query
from tibo.systematics import rows
from tibo.systematics.tree import Index


class ScreenLogic(unittest.TestCase):
    def test_no_pooling(self):
        fixture = json.loads((ROOT / "tests/fixtures/early37.json").read_text())

        def record(d):
            return {"vote": d, "half0": d, "half1": d}

        combined = []
        for a, b, both, either, one, opposite, support, state in fixture:
            pair = flags(record(a), record(b))
            self.assertEqual(
                [pair[k] for k in ("counter", "either", "one", "opposite", "support")],
                [both, either, one, opposite, support],
            )
            pair.update(n_native=int(a != "missing"), n_shared=int(b != "missing"))
            self.assertEqual(disposition([pair]), state)
            if not both:
                combined.append(pair)
        self.assertEqual(disposition([]), "not_challenged")
        self.assertEqual(disposition(combined), "opposite")
        pair = flags(record("xy"), {**record("xy"), "half1": "mixed"})
        self.assertEqual((pair["counter"], pair["stable_halves"]), (1, 0))

    def test_roles(self):
        self.assertEqual(components("m234_3"), ("3.0", ("2.1", "3.0", "4.0")))
        self.assertEqual(components("n1"), ("1.1", ("1.1",)))
        self.assertRaises(ValueError, components, "m234_1")
        self.assertRaises(ValueError, components, "../")
        self.assertTrue(within((1, 2, 3), (1, 4, 3)))
        self.assertFalse(within((1, 3, 3), (2, 2, 3)))
        self.assertRaises(ValueError, within, (1, 2), (1, 2, 3))


class ScreenStudy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = list(rows(RESULTS / "decisions.tsv.gz"))
        cls.summary = run()
        cls.test_id = "g33-11bf80839b25ad5ae9eb"

    def test_counts(self):
        self.assertEqual(len(self.data), 11764)
        self.assertEqual(
            self.summary["counter"], {"total": 12, "already_out": 11, "new": ["i10-n36051"]}
        )
        self.assertEqual(self.summary["sensitivity"], dict(zip(GROUPS, [11734, 2753, 6241, 1081])))
        self.assertEqual(self.summary["states"]["uncovered"], 43)
        self.assertEqual(self.summary["states"]["not_challenged"], 11516)
        for i, n, c, stability in (("1", 230, 17, 16), ("2", 2410, 37, 30)):
            r = self.summary["questions"][i]
            self.assertEqual((r["shared"], r["counter"], r["stable_counter"]), (n, c, stability))
        self.assertEqual(len(list(rows(PROFILES / "scores.tsv.gz"))), 22696)

    def test_disputes(self):
        disputed = list(rows(RESULTS / "retained.tsv"))
        self.assertEqual(
            Counter(r["state2"] for r in disputed),
            {"not_challenged": 20, "supports": 12, "insufficient": 4, "uncovered": 2},
        )
        self.assertEqual(
            Counter(r["state1"] for r in disputed),
            {"not_challenged": 20, "partial": 1, "uncovered": 17},
        )
        self.assertEqual(sum(int(r["strict"]) for r in disputed), 38)

    def test_query(self):
        d = query("i10-n36051")
        self.assertEqual(len(d["positions"]), 24)
        self.assertEqual(
            [d["decisions"][0][k] for k in ("questions", "double", "stable_counter", "working")],
            ["12", "7", "6", "0"],
        )
        panel = query(self.test_id, "m134_1", "6933")
        witness = panel["locus"]
        self.assertEqual(
            witness["integers"],
            {"x": 1, "z": 1, "y": 5, "d": 766, "xz": 707, "xy": 2915, "yz": 208, "u": 0},
        )
        self.assertEqual(
            [s["direction"] for s in witness["example"]["trees"].values()], ["xz", "xz", "yz"]
        )
        self.assertRaisesRegex(
            ValueError,
            "ordered quartet",
            example,
            "m134_1",
            self.test_id,
            "6933",
            [18512, 18510, 18922, 363],
        )
        self.assertRaisesRegex(ValueError, "select a question", query, "i10-n36051", "n1", "6933")

    def test_absence(self):
        r = example("n1", self.test_id, "6514")
        self.assertEqual((r["quartets"], r["sources"][0]["missing_file"]), (0, "0"))
        self.assertNotIn("example", r)
        absent = json.loads((ROOT / "study/g37/counts/manifest.json").read_bytes())["files"]["n1"][
            "empty"
        ]
        self.assertEqual(len(absent), 7)
        missing = next(g for g in absent if g != "6514")
        r = example("n1", self.test_id, missing)
        self.assertEqual((r["quartets"], r["sources"][0]["missing_file"]), (0, "1"))

    def test_identity_after_screen(self):
        members()
        rows_all = list(rows(MEMBER_OUTPUT / "members.tsv"))
        group = {r["left"] for r in rows(MEMBER_OUTPUT / "roles.tsv") if r["role"] == "z"}
        self.assertEqual((len(rows_all), group), (407, {"18512", "18513"}))
        for n in "12":
            self.assertEqual(
                [r["left"] for r in rows_all if r["left"] in group and r["registered" + n] == "1"],
                ["18512"],
            )
        self.assertEqual(sum(r["registered4"] == "1" for r in rows_all), 143)

    def test_identical_layers(self):
        for layer in GROUPS[1:]:
            for suffix in (".tsv.gz", ".nwk"):

                def body(path):
                    return (
                        gzip.decompress(path.read_bytes())
                        if path.suffix == ".gz"
                        else path.read_bytes()
                    )

                self.assertEqual(body(BASE / (layer + suffix)), body(RESULTS / (layer + suffix)))
        adopted = list(rows(RESULTS / "parents.tsv"))
        self.assertEqual(sorted(int(r["descendants"]) for r in adopted), [1, 2, 2, 402])
        old = Index(rows(BASE / "working.tsv.gz"))
        new = Index(rows(RESULTS / "working.tsv.gz"))
        self.assertEqual(set(old.pre) - set(new.pre), {"tbcdf3393e098419e895a22"})
        self.assertEqual(new.tips, old.tips)
        self.assertEqual(
            {k for k in new.pre if old.parent[k] != new.parent[k]}, {r["id"] for r in adopted}
        )
        self.assertLessEqual(
            {r["node"] for r in self.data if r["strict"] == "1"},
            {r["node"] for r in self.data if r["working"] == "1"},
        )
