"""Regression cases for scope, provenance and temporal reasoning using only toy symbols."""
from copy import deepcopy
from unittest import TestCase
from tibo import ROOT
from tibo.event_ops import EventAlgebra
from tibo.notation import read_document
from tibo.timeline import timeline
from tibo.validate import validate


class ClaimScope(TestCase):
    def setUp(self):
        self.d = read_document(ROOT / "tests/fixtures/modern.tel")

    def get(self, collection, key):
        return next(x for x in self.d[collection] if x["id"] == key)

    def link(self, a, p, b):
        r = dict(self.d["relations"][0], id=f"extra{len(self.d['relations'])}",
                 predicate=p, **{"from":a, "to":b})
        self.d["relations"].append(r)
        return r

    def test_composition_requires_intersection(self):
        self.get("events","bx")["taxa"] = ["tx"]
        with self.assertRaisesRegex(ValueError,"composition scope"):
            validate(self.d)

    def test_unsupported_graph_assertions(self):
        self.d["evidence"].append(dict(self.d["evidence"][0],id="against",stance="challenge"))
        for kind,key in (("relations","r0"),("changes","delta")):
            row = self.get(kind,key)
            row["evidence"] = ["against"]
            with self.assertRaisesRegex(ValueError,"lacks supporting"):
                validate(self.d)
            row["evidence"].append("test.line")
            validate(self.d)

    def test_direction_across_other_events(self):
        original = deepcopy(self.d)
        for p in ("causes","secondary","inherits","relaxation","reverses"):
            self.d = deepcopy(original)
            self.link("ax" if p=="causes" else "bx",p,"bx" if p=="causes" else "ax")["warrant"] = "toy"
            self.link("bx","precedes","by")
            self.link("by","precedes","ax")
            with self.assertRaisesRegex(ValueError,"explicit time order"):
                validate(self.d)

    def test_inherited_through_unplaced_event(self):
        ids = [self.link(a,"inherits",b)["id"] for a,b in [("ax","cz"),("cz","ay")]]
        r, = EventAlgebra(validate(self.d)).compare_taxa("tr","tx","ty")["independent_origins"]
        self.assertEqual(r["status"],"unresolved")
        self.assertEqual(r["conflicts"],ids)
        self.assertEqual(r["shared_sources"],["ay"])

    def test_contradictory_presence(self):
        relation = self.link("ax","exclusive","ay")
        r, = EventAlgebra(validate(self.d)).compare_taxa("tr","tx","ty")["independent_origins"]
        self.assertEqual(r["conflicts"],[relation["id"]])
        self.assertEqual(r["status"],"unresolved")

    def test_dated_grandparent_and_model_identity(self):
        root = self.get("nodes","root")
        self.d["nodes"].append(dict(root,id="pair",parent="root"))
        for k in ("nx","ny"):
            self.get("nodes",k)["parent"]="pair"
        self.d["states"] = [s for s in self.d["states"] if s["status"]!="reconstructed"]
        root["times"] = [dict(estimate=1,model="test",evidence=["test.line"])]
        self.get("nodes","nx")["times"] = [dict(estimate=100,model="other",evidence=["test.line"])]
        validate(self.d)
        self.get("nodes","nx")["times"][0]["model"] = "test"
        with self.assertRaisesRegex(ValueError,"dated ancestor"):
            validate(self.d)

    def test_individual_evidence_on_separate_path(self):
        self.get("events","ax")["organisms"] = ["unit"]
        self.d["placements"] = [p for p in self.d["placements"] if p["event"]!="ax"]
        result = timeline(validate(self.d),"tr","tx")
        self.assertEqual(result["events"]["ax"]["organisms"], ["unit"])
        self.assertEqual(result["path"]["material_only"],{"ax":["unit"]})
        self.assertNotIn("ax",result["path"]["unplaced"])

    def test_lineage_footprint(self):
        self.d["lineages"][0].update(node="nx",taxa=["ty"])
        with self.assertRaisesRegex(ValueError,"lineage taxa"):
            validate(self.d)

    def test_partial_descriptor_outside_event(self):
        self.get("events","bx")["level"]=0
        self.d["structures"][0].update(meaning="inferred",events=["bx"],observations=["obs2"])
        with self.assertRaisesRegex(ValueError,"structure observations"):
            validate(self.d)

    def test_compatible_requires_verified_intersection(self):
        p = self.d["projections"][0]
        p["status"] = "compatible"
        matches = p.pop("matches")
        with self.assertRaisesRegex(ValueError,"verified material"):
            validate(self.d)
        matches[0]["identity"] = "verified"
        p["matches"] = matches
        self.get("lineages","joined")["taxa"] = ["tz"]
        with self.assertRaisesRegex(ValueError,"projection scope"):
            validate(self.d)
