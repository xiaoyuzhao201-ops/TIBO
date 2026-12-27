"""Witnesses for descriptor equality, occurrence identity and uncertain history."""
import unittest

from tibo import ROOT
from tibo.catalog import assemble
from tibo.event_ops import EventAlgebra
from tibo.validate import canonical, read, validate


class EventQueries(unittest.TestCase):
    def setUp(self):
        self.d = read(ROOT / "tests/fixtures/synthetic.tel.json")

    def link(self, kind, a, b):
        row = dict(self.d["relations"][0], id=f"edge{len(self.d['relations'])}",
                   predicate=kind, **{"from": a, "to": b})
        self.d["relations"].append(row)
        return row["id"]

    def pair(self):
        self.d["nodes"].append(dict(self.d["nodes"][0], id="pair", parent="root"))
        for n in self.d["nodes"]:
            if n["id"] in ("nx", "ny"):
                n["parent"] = "pair"
        self.d["placements"].append(dict(self.d["placements"][0], id="pb", event="bx", nodes=["pair"]))

    def ops(self):
        return EventAlgebra(validate(self.d))

    def test_shared_child_distinct_roots(self):
        ops = self.ops()
        both = ops.compose(["bx", "by"])
        self.assertEqual(both["composition"], ["r0", "r1", "r2"])
        self.assertEqual(both["occurrences"], {"ax": ["delta"], "ay": ["delta"]})
        self.assertEqual(set(both["gaps"]), {"bx", "by"})
        self.assertEqual(ops.compare(["bx"], ["by"])["occurrences"]["shared"], ["ax"])
        self.assertEqual(ops.decompose("cz")["events"], ["cz"])
        self.assertEqual(ops.compose([])["events"], [])
        self.assertEqual(ops.compose(["bx", "bx"])["composition"], ["r0", "r2"])

    def test_distinct_ids_equal_descriptor(self):
        self.d["changes"].append(dict(self.d["changes"][0], id="copy"))
        self.d["events"][1]["changes"] = ["copy"]
        ops = self.ops()
        comp = ops.compare(["ax"], ["ay"])
        self.assertFalse(comp["same_path"])
        self.assertEqual(comp["occurrences"]["shared"], [])
        self.assertEqual(comp["deltas"]["shared"], ["copy"])
        self.assertEqual(comp["deltas"]["members"], {"copy": ["copy", "delta"]})
        self.assertEqual(ops.equivalence("copy", "delta")["status"], "equal_descriptor")
        self.assertFalse(ops.compare(["ax", "ax"], ["ax"])["same_path"])

    def test_order_through_simultaneity(self):
        a=self.link("simultaneous","ax","bx")
        b=self.link("simultaneous","by","cz")
        edge=self.link("precedes","bx","by")
        ops=self.ops()
        c=ops.constraints(["ax"])
        self.assertEqual(c["simultaneous"]["ax"],["bx"])
        self.assertEqual(c["precedes"]["ax"],["by","cz"])
        self.assertEqual(set(c["closure_edges"]),{a,b,edge})
        self.assertEqual(ops.compare(["cz","ax"],["ax","cz"])["order_violations"],[[["ax","cz"]],[]])

    def test_constraints_across_omitted_intermediate(self):
        self.link("precedes", "ax", "bx")
        self.link("precedes", "bx", "cz")
        self.link("requires", "cz", "by")
        self.link("requires", "by", "bx")
        self.link("conditional", "cz", "ay")
        exclusive = self.link("exclusive", "ax", "cz")
        alternative = self.link("competes", "ax", "cz")
        ops = self.ops()
        c = ops.constraints(["ax", "cz"])
        self.assertEqual(c["conflicts"], [exclusive])
        self.assertEqual(c["alternatives"], [alternative])
        self.assertEqual(c["missing_requirements"], ["bx", "by"])
        self.assertEqual(c["conditional"][0]["to"], "ay")
        self.assertEqual(c["precedes"]["ax"], ["bx", "cz"])
        result = ops.compare(["cz", "ax"], ["ax", "cz"])
        self.assertEqual(result["order_violations"], [[["ax", "cz"]], []])
        self.assertEqual(result["events"]["left"], [])
        self.assertFalse(result["same_path"])

    def test_ancestral_position_is_not_retention(self):
        self.pair()
        self.link("reverses", "ax", "bx")
        self.link("maintains", "ay", "bx")
        self.link("precedes", "ax", "bx")
        result = self.ops().compare_taxa("tr", "tx", "ty")
        self.assertEqual(result["shared"], ["bx"])
        candidate, = result["synapomorphy_candidates"]
        self.assertTrue(candidate["on_mrca_stem"])
        self.assertEqual(candidate["terminal_retention"], "unknown")
        self.assertEqual([rows[0]["predicate"] for rows in candidate["effects"]], ["reverses", "maintains"])
        self.assertIn("order_conflict", candidate["flags"])

    def test_candidate_edges_are_not_stems(self):
        self.pair()
        self.d["placements"][0].update(mode="candidates", nodes=["pair", "nx"])
        self.d["placements"].append(dict(self.d["placements"][-1], event="cz", id="pc"))
        result = self.ops().path("tr", "tx")
        self.assertEqual(result["stem"], ["bx"])
        self.assertEqual({p["event"] for p in result["uncertain"]}, {"ax", "cz"})
        self.assertEqual(result["unplaced"], ["by"])

    def test_network_blocks_unique_inheritance(self):
        self.pair()
        self.d["reticulations"] = [dict(id="net", tree="tr", donor="nz", recipient="nx",
                                         gamma=0.2, evidence=["test.line"], model="abstract",
                                         note=self.d["placements"][0]["note"])]
        result = self.ops().compare_taxa("tr", "tx", "ty")
        self.assertEqual(result["paths"][0]["inheritance"], "unresolved")
        self.assertEqual(result["paths"][1]["reticulations"], [])
        candidate, = result["synapomorphy_candidates"]
        self.assertEqual(candidate["flags"], ["network"])
        self.assertEqual(candidate["status"], "unresolved")

    def test_only_explicit_origins(self):
        self.d["relations"][3]["predicate"] = "inherits"
        report = self.ops().compare_taxa("tr", "tx", "ty")
        self.assertEqual(report["independent_origins"], [])
        self.assertEqual(report["paths"][0]["constraints"]["inherits"]["ax"], ["ay"])
        self.d["relations"][3]["predicate"] = "convergent"
        report = self.ops().compare_taxa("tr", "ty", "tx")
        self.assertEqual(report["independent_origins"][0]["predicate"], "convergent")
        self.assertEqual(report["shared"], [])

    def test_invalid_queries(self):
        ops = self.ops()
        for query, args in [(ops.path, ("bad", "tx")), (ops.path, ("tr", "missing")),
                            (ops.compose, (["bad"],)), (ops.compose, ("ax",)),
                            (ops.equivalence, ("delta", "missing"))]:
            with self.assertRaises(ValueError):
                query(*args)

    def mapped(self):
        self.d["references"][0]["length"] = 3
        self.d["references"].append(dict(self.d["references"][0], id="alt", accession="alt",
                                         version="2", length=10))
        self.d["changes"].append(dict(self.d["changes"][0], id="other", reference="alt",
                                      start=6, end=7, orientation="-"))
        self.d["events"][1]["changes"] = ["other"]
        self.d["homologies"] = [dict(id="mapping", sourceStart=0, sourceEnd=3, targetStart=4,
                                     targetEnd=7, orientation="-", mode="exact",
                                     evidence=["test.line"], **{"from": "ref", "to": "alt"})]
        return self.d["homologies"][0]

    def test_reverse_mapping_is_only_compatible(self):
        self.mapped()
        ops = EventAlgebra(self.d)
        for a, b in [("delta", "other"), ("other", "delta")]:
            self.assertEqual(ops.equivalence(a, b)["status"], "compatible")
        result = ops.compare(["ax"], ["ay"])
        self.assertEqual(result["deltas"]["shared"], [])
        self.assertEqual(result["deltas"]["cross_reference"][0]["status"], "compatible")
        self.assertEqual(result["occurrences"]["shared"], [])

    def test_structural_fields_are_part_of_the_descriptor(self):
        def segment(a, b):
            return dict(reference="ref", start=a, end=b, orientation="+")

        self.mapped()
        x, y = self.d["changes"][:2]
        for row in (x, y):
            row.update(kind="duplication", destination=segment(1, 1))
        self.assertEqual(EventAlgebra(self.d).equivalence("delta", "other")["status"],
                         "unresolved_structure")
        y.update(**segment(0, 1), destination=segment(3, 3))
        ops = EventAlgebra(self.d)
        self.assertEqual(ops.equivalence("delta", "other")["status"], "different_descriptor")
        self.assertEqual(ops.compare(["ax"], ["ay"])["deltas"]["shared"], [])
        for row in (x, y):
            del row["destination"]
            row.update(kind="rearrangement", after=dict(type="literal", value="◇○"),
                       segments=[segment(2, 3), segment(1, 2)])
        self.assertEqual(EventAlgebra(self.d).equivalence("delta", "other")["status"], "equal_descriptor")
        y["segments"].reverse()
        self.assertEqual(EventAlgebra(self.d).compare(["ax"], ["ay"])["deltas"]["shared"], [])
        del y["segments"]
        self.assertEqual(EventAlgebra(self.d).compare(["ax"], ["ay"])["deltas"]["unresolved_structure"],
                         ["other"])

    def test_partial_ambiguous_and_wrong_direction(self):
        mapping = self.mapped()

        def status():
            return EventAlgebra(self.d).equivalence("delta", "other")["status"]

        self.d["changes"][1]["orientation"] = "+"
        self.assertEqual(status(), "unresolved_orientation")
        mapping.update(mode="partial")
        self.assertEqual(status(), "unresolved_mapping")
        self.d["homologies"].append(dict(mapping, id="altmap", mode="candidate",
                                         targetStart=1, targetEnd=4))
        self.assertEqual(status(), "ambiguous")
        self.d["homologies"].clear()
        self.assertEqual(status(), "unmapped")

    def test_forward_mapping_unknown_and_challenged(self):
        mapping = self.mapped()
        mapping["orientation"] = "+"
        other = self.d["changes"][1]
        other.update(start=4, end=5, orientation="+")

        def status():
            return EventAlgebra(self.d).equivalence("delta", "other")["status"]

        self.assertEqual(status(), "compatible")
        other["before"] = {"type": "unknown"}
        self.d["events"][1]["changes"] = ["delta"]
        self.assertEqual(status(), "unresolved_state")
        self.d["evidence"].append(dict(self.d["evidence"][0], id="objection", stance="challenge"))
        mapping["evidence"].append("objection")
        self.assertEqual(status(), "unresolved_mapping")

    def test_challenge_keeps_shared_position(self):
        self.pair()
        self.d["evidence"].append(dict(self.d["evidence"][0], id="objection", stance="challenge"))
        self.d["placements"][-1]["evidence"] = ["test.line", "objection"]
        report = self.ops().compare_taxa("tr", "tx", "ty")
        self.assertEqual(report["shared"], ["bx"])
        self.assertEqual(report["synapomorphy_candidates"][0]["flags"], ["challenged"])


class LiteratureQueries(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ops = EventAlgebra(assemble())

    def test_seagrass(self):
        result = self.ops.compare_taxa("ma10", "s01", "s04")
        reversed_pair = self.ops.compare_taxa("ma10", "s04", "s01")
        for field in ("shared", "union", "mrca", "independent_origins"):
            self.assertEqual(result[field], reversed_pair[field])
        canonical(result)
        self.assertEqual(result["shared"], ["e05"])
        self.assertEqual(result["left"], ["e07"])
        self.assertEqual(result["right"], ["e06"])
        self.assertEqual([(r["id"], r["both_stem"]) for r in result["independent_origins"]],
                         [("r04", False), ("r07", True)])
        self.assertFalse(result["synapomorphy_candidates"][0]["on_mrca_stem"])
        self.assertIn("e05", self.ops.path("ma10", "s05")["out_of_scope"])
        self.assertNotIn("e05", self.ops.path("ma10", "s05")["stem"])
        self.assertEqual(self.ops.decompose("e01")["events"], ["e01", "e02", "e03", "e04"])

    def test_reticulation_on_one_model(self):
        self.assertEqual(self.ops.path("h1", "f02")["reticulations"][0]["id"], "net01")
        self.assertEqual(self.ops.path("h0", "f02")["reticulations"], [])
