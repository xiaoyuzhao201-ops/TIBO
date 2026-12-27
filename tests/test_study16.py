"""Synthetic TEL 0.16 document tests. No real data or backing resources."""

import unittest
from copy import deepcopy
from pathlib import Path

from jsonschema import Draft202012Validator

from tibo import ROOT
from tibo.notation import decode, encode, read_document
from tibo.schema import SCHEMA
from tibo.store import connect, export, ingest, trace
from tibo.study_validation import checksum, content, signature
from tibo.validate import validate

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class LinkedStudyDocument(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = read_document(FIXTURES / "study16.tel")
        cls.schema = Draft202012Validator(SCHEMA)

    def test_synthetic_roundtrip_and_roles(self):
        d = self.doc
        self.assertEqual(d["dataset"], "synthetic")
        self.assertTrue(all(not d[k] for k in ("taxa", "trees", "nodes")))
        self.assertEqual(
            d["researchBundles"][0]["parent"]["digest"],
            checksum(read_document(ROOT / "tests/fixtures/modern.tel")),
        )
        self.assertEqual(decode(encode(d)), d)
        with connect(":memory:") as db:
            self.assertTrue(ingest(db, d))
            self.assertFalse(ingest(db, d))
            self.assertEqual(export(db, d["release"]), d)
            profile = d["historyProfiles"][0]
            self.assertEqual(
                db.execute(
                    "SELECT coverage,cost_gain,cost_loss FROM history_optima WHERE release=? AND id=?",
                    (d["release"], profile["id"]),
                ).fetchone(),
                tuple(profile[k] for k in ("coverage", "costGain", "costLoss")),
            )
            roles = {r["role"] for r in trace(db, d["release"], "claim")}
            self.assertTrue(
                {f"comparisons.0.{z}" for z in ("base", "nearLeft", "nearRight", "common")} <= roles
            )
            self.assertTrue({"extensions.0.unique", "extensions.1.unique", "usedBy.claims"} <= roles)

    def reject(self, edits):
        # Apply one semantic contradiction at a time and reseal the content.
        # A failed digest or malformed JSON must not mask a missing constraint.
        for field, value in edits:
            with self.subTest(field=field):
                d = deepcopy(self.doc)
                obj = d
                *path, tail = field.split(".")
                for part in path:
                    obj = obj[int(part)] if part.isdigit() else obj[part]
                if value is None:
                    del obj[tail]
                else:
                    obj[tail] = value
                self.reject_document(d)

    def reject_document(self, d):
        d["researchBundles"][0]["content"] = content(d)
        self.schema.validate(d)
        with self.assertRaises(ValueError):
            validate(d)

    def accept_document(self, d):
        d["researchBundles"][0]["content"] = content(d)
        validate(d)

    def test_identity_and_conditions(self):
        self.reject(
            [
                ("memberSets.0.records", list(reversed(self.doc["memberSets"][0]["records"]))),
                ("registrations.1.anchors", "0" * 64),
                ("registrations.1.predecessor", "reg.new"),
                ("studyPlans.1.prior", ["current"]),
                ("classifications.2.contractionOf", "before.strict"),
                ("reidentifications.0.blockers.0.outside", ["tbm000008"]),
                ("branchDecisions.0.sourceStrict", False),
                ("branchDecisions.0.extensions.1.ways", "2"),
            ]
        )

    def test_closed_scope(self):
        self.reject(
            [
                ("registrations.1.unitColumn", "old"),
                ("evidenceFiles.1.columns", ["id", "junk"]),
                ("quartetPanels.0.d", 900),
                ("studyPlans.2.prior", ["link"]),
                ("studyPlans.3.registration", "reg.old"),
                ("studyPlans.4.registration", "reg.old"),
                ("researchBundles.0.parent.tel", "not_a_tel_version"),
                ("researchBundles.0.publicRelease", "unrelated"),
            ]
        )
        d = deepcopy(self.doc)
        raw = [f"tbm{i:06}" for i in range(1, 11)]
        digest = signature(raw)
        d["memberSets"].append(
            {
                "id": "tbg" + digest[:20],
                "space": "records",
                "records": raw,
                "signature": digest,
                "evidence": ["ev.test"],
            }
        )
        self.reject_document(d)

    def test_cut_and_equal_cannot_coexist(self):
        d = deepcopy(self.doc)
        s = d["reidentifications"][0]
        mirror = {k: s[k] for k in ("study", "original", "target", "group", "evidence")}
        d["reidentifications"].append(dict(mirror, id="other", model="joint", state="exact"))
        self.reject_document(d)

    def test_known_side_of_added_anchor(self):
        self.reject([("reidentifications.0.addedAnchors", 1)])
        # Reverse the cut so the known anchor is outside the old group.
        d = deepcopy(self.doc)
        cut = d["reidentifications"][0]
        unit = cut["blockers"][0]
        unit["inside"], unit["outside"] = unit["outside"], unit["inside"]
        raw = ["tbm000002", "tbm000007"]
        group = d["memberSets"][2]
        group.update(records=raw, signature=signature(raw), id="tbg" + signature(raw)[:20])
        cut["group"] = group["id"]
        self.reject_document(d)
        cut["addedAnchors"] = 1
        self.accept_document(d)

    def test_optional_record_limits_distinct_extensions(self):
        d = deepcopy(self.doc)
        extra = ["tbm000001", "tbm000002", "tbm000007", "tbm000008"]
        k = "tbg" + signature(extra)[:20]
        d["memberSets"].append(
            dict(d["memberSets"][1], id=k, records=extra, signature=signature(extra))
        )
        for e in d["branchDecisions"][0]["extensions"]:
            del e["unique"]
            e.update(status="many", high=k, ways="2")
        self.accept_document(d)
        for e in d["branchDecisions"][0]["extensions"]:
            e["ways"] = "3"
        self.reject_document(d)

    def test_split_cannot_be_a_complete_expression(self):
        d = deepcopy(self.doc)
        split = d["reidentifications"][0]["group"]
        for e in d["branchDecisions"][0]["extensions"]:
            e.update(low=split, high=split, unique=split)
        self.reject_document(d)

    def test_stricter_anchor_layer_can_relax_full_membership(self):
        d = deepcopy(self.doc)
        ext = d["branchDecisions"][0]["extensions"]
        zero = {"layer": "working", "ways": "0", "status": "none", "conflict": "toy"}
        one = ext[1]
        ext[0] = zero
        d["researchBundles"][0]["content"] = content(d)
        validate(d)
        ext[:] = [dict(one, layer="working"), dict(zero, layer="strict")]
        self.reject_document(d)

    def test_equal_numbers_require_same_bounds(self):
        d = deepcopy(self.doc)
        extra = ["tbm000001", "tbm000002", "tbm000007", "tbm000008"]
        k = "tbg" + signature(extra)[:20]
        d["memberSets"].append(
            {
                "id": k,
                "evidence": ["ev.test"],
                "space": "records",
                "records": extra,
                "signature": signature(extra),
            }
        )
        ext = d["branchDecisions"][0]["extensions"]
        ext[1].update(low=k, high=k, unique=k)
        self.reject_document(d)

    def test_windows_and_comparison(self):
        prefix = "branchDecisions.0."
        case = prefix + "comparisons.0."
        panel = "quartetPanels.0."
        windows = self.doc["quartetPanels"][0]["windows"]
        self.reject(
            [
                (panel + "measurements", "matrix"),
                (panel + "windows", windows + [dict(windows[0], direction="mixed")]),
                (panel + "windows.0.nEven", 2),
                (panel + "windows.3.odd", "xz"),
                (panel + "z", 3),
                (case + "opponent", self.doc["branchDecisions"][0]["comparisons"][0]["candidate"]),
                (case + "common", None),
                (prefix + "matched", "supports"),
                (prefix + "native", "supports"),
                (prefix + "tests", 0),
                (prefix + "halves", True),
                (prefix + "keepWorking", True),
            ]
        )

    def test_transition_and_history(self):
        q = "quartetTransitions.0."
        h = "historyProfiles.0."
        self.reject(
            [
                (q + "matchedRight", "mixed"),
                (q + "nativeRight", "missing"),
                (q + "choices", 3),
                (q + "minimumSwitches", 1),
                (q + "directMinimum", {"numerator": "2", "denominator": "2"}),
                (q + "directMinimum", {"numerator": "1", "denominator": "2"}),
                (q + "first.leftTree", "((1,,2)(3,,4));"),
                (q + "first.leftTree", "((1,3),(2,4));"),
                (h + "observations", "no_observations"),
                (h + "unknown", 7),
                (h + "optima", [{"root": "0", "gains": 0, "losses": 1}]),
            ]
        )

    def test_register_and_tree_cardinality(self):
        # A claimed cut of a pair is impossible in an all-singleton register.
        self.reject(
            [
                ("registrations.1.unitCount", 8),
                ("registrations.1.partition", self.doc["registrations"][0]["partition"]),
            ]
        )
        d = deepcopy(self.doc)
        before = d["classifications"][1]
        before["groups"] = 0
        for f in d["evidenceFiles"]:
            if f["id"] == before["topology"]:
                f["rowCount"] -= 1
        self.reject_document(d)

    def test_unique_splits_a_known_unit_by_membership(self):
        d = deepcopy(self.doc)
        group = d["memberSets"][1]
        # This is a different group from the recorded split. It omits
        # tbm000007, a unit partner of tbm000001, and adds tbm000008.
        group["records"][-1] = "tbm000008"
        group["signature"] = signature(group["records"])
        group["id"] = "tbg" + group["signature"][:20]
        for e in d["branchDecisions"][0]["extensions"]:
            e.update(low=group["id"], high=group["id"], unique=group["id"])
        self.reject_document(d)

    def test_same_sites_and_union(self):
        # With no extra sites S and N describe the very same observations.
        self.reject([("quartetPanels.0.windows.1.direction", "mixed")])
        d = deepcopy(self.doc)
        for w in d["quartetPanels"][0]["windows"]:
            if w["usable"]:
                w.update(nEven=2, nOdd=0, even=w["direction"], odd="missing")
        # The registered total is two original loci, so at most one is even.
        self.reject_document(d)
        d = deepcopy(self.doc)
        for w in d["quartetPanels"][0]["windows"]:
            if w["usable"]:
                w.update(usable=4, nEven=2, nOdd=2, even=w["direction"], odd=w["direction"])
        d["quartetTransitions"][0].update(usable=4, loci=4, choices=4, switched=4, minimumSwitches=4)
        d["researchBundles"][0]["content"] = content(d)
        validate(d)
        d["quartetPanels"][0]["windows"][0].update(odd="xy", even="xy")
        self.reject_document(d)

    def test_equal_exteriors_reuse_the_same_comparison(self):
        d = deepcopy(self.doc)
        panel = deepcopy(d["quartetPanels"][0])
        panel["digest"] = signature(["1|2|3|4,5,7"])
        panel["id"] = "g33-" + panel["digest"][:20]
        d["quartetPanels"].append(panel)
        # A same-size subset of the original exterior must be the full set.
        d["branchDecisions"][0]["comparisons"][0]["common"] = panel["id"]
        self.reject_document(d)

    def test_limit_case_direct_counts(self):
        d = deepcopy(self.doc)
        q = d["quartetTransitions"][0]
        q.update(
            directMean={"numerator": "1", "denominator": "2"},
            directMinimum={"numerator": "1", "denominator": "2"},
        )
        # Each measured locus has one quartet. Direct fractions are binary.
        self.reject_document(d)
        d = deepcopy(self.doc)
        q = d["quartetTransitions"][0]
        q["first"].update(right="yz", rightTree="((2,3),(1,4));")
        self.reject_document(d)
        d = deepcopy(self.doc)
        d["quartetTransitions"][0].update(choices=7, switched=7)
        self.reject_document(d)

    def test_known_terminal_cost_upper_bound(self):
        d = deepcopy(self.doc)
        d["historyProfiles"][0].update(score=3, optima=[{"root": "0", "gains": 3, "losses": 0}])
        self.reject_document(d)

    def test_unconstrained_binary_root(self):
        d = deepcopy(self.doc)
        row = d["historyProfiles"][0]
        row.update(root="free", observed=1, unknown=5)
        self.reject_document(d)
        row.update(observed=0, unknown=6, observations="no_observations", score=0)
        row["optima"] = [{"root": "0", "gains": 0, "losses": 0}]
        self.reject_document(d)
        row["optima"].append({"root": "1", "gains": 0, "losses": 0})
        self.accept_document(d)

    def test_history_under_other_weights(self):
        d = deepcopy(self.doc)
        rows = d["historyProfiles"]
        other = dict(rows[0], id="cost2", costGain=2, score=2)
        rows.append(other)
        self.accept_document(d)
        # Repricing the first assignment costs two, hence four cannot win.
        other.update(score=4, optima=[{"root": "0", "gains": 2, "losses": 0}])
        self.reject_document(d)
