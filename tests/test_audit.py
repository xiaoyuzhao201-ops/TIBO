from copy import deepcopy
import gzip
import unittest
from tibo import ROOT
from tibo.algebra import decompose
from tibo.catalog import assemble, RELEASE
from tibo.graph import Tree
from tibo.sensitivity import scan
from tibo.store import connect, export, ingest, trace, digest
from tibo.validate import canonical, loads, parse, validate


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = assemble()
        cls.fixture = parse(ROOT/"tests/fixtures/synthetic.tel.json")

    def test_kde_interval(self):
        e = next(x for x in self.doc["events"] if x["id"]=="e05")
        self.assertEqual(e["times"][0]["interval"],"CI90")
        self.assertIn("ma.age",e["evidence"])

    def test_cross_grain(self):
        a,b = (Tree(self.doc,x) for x in ("h2","pa14"))
        self.assertEqual(a.project("h2.pair", b),("incompatible_scope",[]))

    def test_old_checked_and_new(self):
        old = loads(gzip.decompress((ROOT/"data/history/r20261226.1.tel.json.gz").read_bytes()).decode())
        self.assertEqual(digest(canonical(old)),"aec39d2dab937bdc360fcbcc2e4276dcd105e7bd66c7cfb4dac8ebef58c6484d")
        with connect(":memory:") as db:
            ingest(db,old)
            ingest(db,self.doc)
            diffs=db.execute("select new_release,id,status from scientific_diff").fetchall()
            self.assertIn((RELEASE,"ma.age","added"),diffs)
            self.assertIn((old["release"],"ma.age","removed"),diffs)
            self.assertEqual(export(db,old["release"]),old)
            self.assertEqual({"study","metric","direct"},{l["role"] for l in trace(db,RELEASE,"pa14.n002")})
            self.assertEqual({"study","placement"},{l["role"] for l in trace(db,RELEASE,"ma10.pz")})

    def test_conflicting_observation(self):
        d = deepcopy(self.doc)
        o = dict(d["observations"][0],id="duplicate",value="fresh")
        d["observations"].append(o)
        with self.assertRaisesRegex(ValueError,"duplicate habitat"):
            scan(d)
        o["evidence"]=["chen.h0"]
        self.assertEqual(scan(d),scan(self.doc))

    def test_node_is_not_tip(self):
        d = deepcopy(self.doc)
        d["nodes"][0]["taxon"] = "s01"
        with self.assertRaisesRegex(ValueError,"reserved"):
            validate(d)

    def test_no_backdoor_causality(self):
        d = deepcopy(self.doc)
        d["metrics"][0].update(target="e01",axis="causality")
        with self.assertRaisesRegex(ValueError,"target or axis"):
            validate(d)

    def test_placement_ambiguity(self):
        d=deepcopy(self.doc)
        d["placements"].append(dict(d["placements"][0],id="later"))
        with self.assertRaisesRegex(ValueError,"duplicate placement"):
            validate(d)
        d["placements"].pop()
        d["placements"][0]["evidence"]=["ma.order"]
        with self.assertRaisesRegex(ValueError,"unsupported placement"):
            validate(d)

    def test_partial_order(self):
        d=deepcopy(self.fixture)
        for i,(s,r,o) in enumerate([("ax","precedes","bx"),("bx","precedes","by"),("ax","unordered","by")]):
            d["relations"].append({**d["relations"][0],"id":f"order{i}","from":s,"predicate":r,"to":o})
        with self.assertRaisesRegex(ValueError,"contrary temporal"):
            validate(d)
        d["relations"][-1].update({"from":"ay","to":"ax","predicate":"independent"})
        with self.assertRaisesRegex(ValueError,"duplicate symmetric"):
            validate(d)

    def test_occurrences_are_not_deltas(self):
        self.assertEqual(decompose(self.fixture,"bx")["occurrences"],{"ax":["delta"],"ay":["delta"]})
        self.assertEqual(set(decompose(self.fixture,"by")["gaps"]),{"by"})
        self.assertEqual(decompose(self.doc,"e01")["occurrences"],{})

    def test_network_projection(self):
        d=deepcopy(self.doc)
        edge=d["reticulations"][0]
        self.assertEqual(edge["gamma"],0.143)
        for bad in ({"recipient":"h0.f02"},{"donor":"h1.root"},{"gamma":1.2}):
            doc=deepcopy(self.doc)
            doc["reticulations"][0].update(bad)
            with self.assertRaises(ValueError):
                validate(doc)
        d["reticulations"].append(dict(edge, id="back",recipient=edge["donor"],donor=edge["recipient"]))
        with self.assertRaisesRegex(ValueError,"cycle"):
            validate(d)
