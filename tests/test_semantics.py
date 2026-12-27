import itertools
import json
import unittest
from tibo import ROOT
from tibo.schema import SCHEMA
from tibo.validate import validate, read, loads, canonical
from tibo.algebra import Edit, run, preimage, compare, explain
from tibo.graph import Tree


class Language(unittest.TestCase):
    def setUp(self):
        self.d = read(ROOT/"tests/fixtures/synthetic.tel.json")

    def reject(self, msg):
        with self.assertRaisesRegex(ValueError, msg):
            validate(self.d)

    def test_schema_and_roundtrip(self):
        self.assertEqual(read(ROOT/"docs/tel/tel.schema.json"), SCHEMA)
        self.assertEqual(validate(loads(canonical(self.d))), self.d)
        self.assertEqual([x["value"] for x in self.d["metrics"]], [0, None])

    def test_duplicate_json_keys_nonfinite(self):
        for s in ['{"a":1,"a":2}', '[NaN]', '[Infinity]']:
            with self.assertRaises(ValueError):
                loads(s)

    def test_missing_source(self):
        self.d["evidence"][0]["source"] = "tx"
        self.reject("bad reference")

    def test_identity_collision(self):
        self.d["taxa"][1]["id"] = "tx"
        self.reject("duplicate identifier")

    def test_composition_is_dag(self):
        self.assertEqual(explain(self.d,"bx"), (["delta"], []))
        self.assertEqual(explain(self.d,"by"), (["delta"], []))
        self.assertEqual(explain(self.d,"cz"), ([], ["cz"]))
        self.d["relations"][0]["to"] = "by"
        self.d["relations"][1]["to"] = "bx"
        self.reject("includes cycle")

    def test_bad_parent(self):
        self.d["nodes"][1]["parent"] = "nx"
        self.reject("cycle")

    def test_span(self):
        self.d["changes"][0]["end"] = 3
        self.reject("coordinates")

    def test_unknown_not_A(self):
        self.d["changes"][0]["after"] = dict(type="unknown")
        self.reject("unknown")

    def test_observation_not_history(self):
        self.d["changes"][0]["meaning"] = "observed"
        self.reject("observation")

    def test_distribution(self):
        self.d["changes"][0]["before"] = dict(type="distribution", weights={"a":0.4,"b":0.2})
        self.reject("weights")

    def test_footprint(self):
        self.d["placements"][0]["nodes"] = ["ny"]
        self.reject("footprint")

    def test_cause(self):
        self.d["relations"][-1]["predicate"] = "causes"
        self.reject("causal")

    def test_raw_scales(self):
        self.d["metrics"][0].update(measure="LPP",value=80)
        self.reject("metric range")

    def test_scope(self):
        self.d["dataset"]="literature"
        self.reject("source URL")

    def test_tree(self):
        t = Tree(self.d,"tr")
        self.assertEqual(t.mrca(["tx","ty"]),"root")
        self.assertEqual(t.project("nx", t), ("exact",["nx"]))
        with self.assertRaises(ValueError):
            t.mrca(["absent"])


class Formal(unittest.TestCase):
    def test_equal_outcome_different_paths(self):
        up, alt, down = Edit("x",0,"○","◇"), Edit("y",0,"○","◇"), Edit("z",0,"◇","○")
        self.assertEqual(run("○",[up,down]),run("○",[]))
        self.assertEqual(compare([up],[alt])["shared"], set())
        self.assertEqual(compare([up],[alt],"delta")["shared"], {up.delta})
        self.assertEqual(compare([up,down],[down,up])["same_path"],False)
        self.assertEqual(list(preimage("◇",[(),(up,),(alt,)],"○◇",1)),
                         [("○",("x",)),("○",("y",)),("◇",())])
        with self.assertRaises(ValueError):
            run("○",[down,up])

    def test_associativity_where_defined(self):
        steps = (Edit("x",0,"a","b"),Edit("y",0,"b","a"),Edit("z",1,"","z"))
        def maybe(fn):
            try: return fn()
            except ValueError: return None
        for a,b,c in itertools.product(steps, repeat=3):
            for state in ("","a","b","ab"):
                self.assertEqual(maybe(lambda:run(run(state,[a,b]),[c])),
                                 maybe(lambda:run(run(state,[a]),[b,c])))
