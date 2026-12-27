"""Public G29 rows and deliberately invalid in-memory copies. No trait attachment."""

import unittest
from copy import deepcopy

from jsonschema import Draft202012Validator

from tibo import ROOT
from tibo.schema import SCHEMA
from tibo.study_files import Resources
from tibo.study_histories import assemble_histories, forms, history_context
from tibo.study_validation import histories


class StudyHistories(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = Resources(ROOT)
        cls.doc = {"historyProfiles": [], "formProfiles": []}
        assemble_histories(cls.doc, cls.files)
        cls.binary = cls.doc["historyProfiles"]
        cls.four = cls.doc["formProfiles"]
        cls.profiles = {p["id"]: p for p in cls.binary + cls.four}
        # Only the history-side interface is under test here. The complete
        # registration and classification records are tested by the builder.
        cls.idx = {"plan.g29": {"geometry": "histories", "prior": ["source"]}}
        for p in cls.binary:
            if "classification" in p:
                sample = p["sampling"]
                cls.idx[p["classification"]] = {
                    "study": "source",
                    "terminals": sample["full"],
                    "space": "anchors" if sample["kind"] == "anchor" else "units",
                }
        cls.validator = Draft202012Validator(SCHEMA["$defs"]["formProfile"])

    def test_all_fixed_tree_results(self):
        self.assertEqual((len(self.binary), len(self.four), len(self.profiles)), (4212, 936, 5148))
        histories(self.binary, self.idx)
        forms(self.four, self.idx)
        history_context(self.doc, self.idx)
        # Round-trip every joint optimum, including the actual ancestral root.
        exact = {}
        for p in self.profiles.values():
            form = p["traitCode"] == "author_form"
            cost = p["cost"] if form else f"{p['costGain']}:{p['costLoss']}"
            fields = (
                ("root", "fromLand", "fromEmergent", "fromSubmerged", "exits")
                if form
                else ("root", "gains", "losses")
            )
            rows = "|".join(",".join(str(v[k]) for k in fields) for v in p["optima"])
            key = (p["view"], p["traitCode"], p["coverage"], p["root"], cost)
            self.assertNotIn(key, exact)
            exact[key] = (str(p["score"]), rows)
        for r in self.files.read("g29.results.exact"):
            key = tuple(r[k] for k in ("view", "field", "scope", "root", "cost"))
            self.assertEqual(exact.pop(key), (r["score"], r["optima"]))
        self.assertFalse(exact)

    def test_classification_links_and_induced_boundary(self):
        classes = {p["view"]: p.get("classification") for p in self.four}
        self.assertEqual(len(classes), 39)
        self.assertEqual(
            {k for k, v in classes.items() if not v},
            {"kew4", "nuclear", "chen", "onekp", "g10", "g28_working_min", "g28_strict_min"},
        )
        self.assertEqual(classes["g23_challenged"], "class.g23.challenged")
        self.assertEqual(classes["g26_working"], "class.g26.expanded_joint.working")
        self.assertEqual(classes["g27_strict_linked"], "class.g27.g25.strict")
        self.assertEqual(classes["expanded_stable"], "class.expanded_stable")
        a = self.profiles["h29.g28_working.author_form.all.0.equal"]
        s = a["sampling"]
        self.assertEqual(
            (s["records"], s["units"], s["outside"], s["boundary"]), (576, 362, 21643, "compatible")
        )
        self.reject(dict(a, sampling=dict(s, boundary="exact")))
        self.reject(dict(a, classification="class.g28.strict"))
        b = self.profiles["h29.g28_working_min.author_form.all.0.equal"]
        self.reject(dict(b, classification="class.g28.working"))

    def reject(self, *rows):
        for r in rows:
            self.validator.validate(r)
        with self.assertRaises(ValueError):
            forms(rows, self.idx)
            history_context({"historyProfiles": [], "formProfiles": rows}, self.idx)

    def test_linked_records_do_not_add_leaves(self):
        native = self.profiles["h29.g27_working.author_form.all.0.equal"]
        linked = self.profiles["h29.g27_working_linked.author_form.all.0.equal"]
        s = linked["sampling"]
        self.assertEqual((s["units"], s["records"], s["coding"]), (301, 301, 506))
        self.assertEqual(dict(native["sampling"], coding=506, linked=True), s)
        self.reject(dict(linked, sampling=dict(s, linked=False)))
        self.reject(dict(linked, sampling=dict(s, units=506)))
        self.reject(native, dict(linked, sampling=dict(s, topology="0" * 64)))

    def test_unobserved_allows_every_root(self):
        rows = self.binary + self.four
        unknown = [p for p in rows if p["observations"] == "no_observations"]
        self.assertEqual(len(unknown), 132)
        self.assertEqual({p["view"] for p in unknown}, {"onekp"})
        a = self.profiles["h29.onekp.author_form.direct.free.ordered"]
        self.assertEqual((a["observed"], a["unknown"], a["score"]), (0, 6, 0))
        self.assertEqual({o["root"] for o in a["optima"]}, set("0123"))
        self.reject(dict(a, observations="observed"))
        self.reject(dict(a, optima=a["optima"][:2]))
        b = self.profiles["h29.onekp.marine.all.free.1-1"]
        with self.assertRaises(ValueError):
            history_context(
                {"historyProfiles": [dict(b, optima=b["optima"][:1])], "formProfiles": []}, self.idx
            )

    def test_scores_include_unreported_changes(self):
        a = self.profiles["h29.kew4.author_form.all.0.equal"]
        self.assertEqual(a["score"], 11)
        self.assertEqual(
            a["optima"][0],
            {"root": "0", "fromLand": 0, "fromEmergent": 1, "fromSubmerged": 1, "exits": 1},
        )
        # Three changes involving the marine state are only part of the cost.
        forms([a], self.idx)
        self.reject(dict(a, score=2))
        self.reject(dict(a, score=3, optima=a["optima"][:1]))
        self.reject(dict(a, score=81))
        self.reject(dict(a, optima=[dict(a["optima"][0], root="2")]))
        self.reject(dict(a, stateCounts=dict(a["stateCounts"], **{"0": 1})))
        b = self.profiles["h29.kew4.author_form.all.0.ordered"]
        self.reject(dict(b, score=5, optima=[dict(b["optima"][0], fromLand=2, fromSubmerged=0)]))
        self.reject(a, dict(b, score=10))

    def test_actual_roots_and_joint_ties(self):
        free = self.profiles["h29.g27_working.author_form.all.free.equal"]
        fixed = self.profiles["h29.g27_working.author_form.all.1.equal"]
        self.assertEqual(len(free["optima"]), 9)
        self.assertEqual(free["optima"], fixed["optima"])
        self.reject(fixed, dict(free, optima=free["optima"][:-1]))
        self.reject(fixed, dict(free, observed=free["observed"] + 1))
        self.reject(free, dict(free, id="another"))
        other = deepcopy(free)
        other["stateCounts"]["0"] += 1
        other["stateCounts"]["1"] -= 1
        self.reject(fixed, other)
