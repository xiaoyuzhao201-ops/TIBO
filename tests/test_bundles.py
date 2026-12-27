"""Tied optima, ineligible ancestors, alternative assumptions and missing support."""
import json
from itertools import combinations
import unittest

from tibo import ROOT
from tibo.notation import read_document
from tibo.research import upgrade
from tibo.validate import validate
from tibo.systematics.bundles import (options,intersections,pin,conditions,dependence)
from tibo.systematics.extensions import limits,fixed
from tibo.systematics.tree import Index
from tibo.systematics.domain_query import model


def subsets(items):
    for n in range(len(items)+1):
        yield from map(set,combinations(items,n))


class Bundles(unittest.TestCase):
    def setUp(self):
        self.f={"outer":{0,1,2},"inner":{0,1},"other":{3,4}}
        self.tip=["a","b","c","d","e"]
        self.dom=[{2,3,4},{2,3},{2,4},{4,5},{2,4}]
        self.tree=Index([dict(id=k,parent=p,sample=s) for k,p,s in
               (("r","",""),("v","r",""),("a","v","A"),("b","v","B"),("c","r","C"))])
        self.edges=intersections(self.f,self.dom)
        self.all=set(self.f)

    def test_coincident_and_failed_parents(self):
        a,b,new=pin(self.f,self.all,self.edges,self.dom)
        self.assertEqual(new,[{2},{2},{2},{4},{4}])
        self.assertEqual(a["inner"],"outer")
        alt=[{2,3},{2,3},{4},{4,5},{5}]
        cases=intersections(self.f,alt)
        retained={k for k in self.f if self.edges[k] and cases[k]}
        self.assertEqual(retained,{"inner","other"})
        self.assertEqual(pin(self.f,retained,cases,alt)[0]["inner"],"inner")
        self.assertEqual(pin(self.f,retained,self.edges,self.dom)[2][:3],[{2,3},{2,3},{2,4}])
        with self.assertRaisesRegex(ValueError,"common edge"):
            pin(self.f,self.all,cases,alt)

    def test_crossing_even_with_common_parent(self):
        f={**self.f,"cross":{1,2}}
        with self.assertRaisesRegex(ValueError,"crossing"):
            pin(f,set(f),intersections(f,self.dom),self.dom)

    def test_direct_truth_table(self):
        a,b,new=pin(self.f,self.all,self.edges,self.dom)
        before=dict(limits(self.tree,self.dom))
        after=dict(limits(self.tree,new))
        targets={f"{v}{mask}":(v,mask) for v in self.tree.pre for mask in fixed(after[v]) if mask not in fixed(before[v])}
        self.assertTrue(targets)
        truth=dict(conditions(self.tree,self.tip,self.f,self.edges,a,before,after,{v:v for v in self.tree.pre},targets))
        cert={r["id"]:r for r in dependence({k:{"one":v} for k,v in truth.items()})}
        for chosen in subsets(self.f):
            restricted=pin(self.f,chosen,self.edges,self.dom)[2]
            local=dict(limits(self.tree,restricted))
            for k,(v,m) in targets.items():
                allowed=any(all(chosen.intersection(s) for s in row.values()) for row in truth[k].values())
                self.assertEqual(allowed,m in fixed(local[v]))
                if not chosen-{"outer","other"}:
                    self.assertEqual(allowed,any(set(piece)<=chosen for piece in json.loads(cert[k]["components"])))

    def test_combine_endpoints_and_ties(self):
        result,=dependence({"key":{"first":{"D":{"a":["p","b"]},"I":{"b":["q"]}},
                                     "second":{"I":{"c":["p"],"d":["r"]}}}})
        self.assertEqual(result["essential"],"p,r")
        self.assertEqual(result["minimum"],2)
        self.assertEqual(json.loads(result["components"]),[["p","r"]])

    def test_models(self):
        base=[dict(unit="u",hull="1-3")]
        test=[dict(unit="u",compatible="1",drop_a="2",drop_b="1")]
        for mode,correct in [("wide",{1,2,3}),("guarded",{1,2}),("compatible",{1})]:
            self.assertEqual(list(options(mode,["u"],base,test,3,("compatible","drop_a","drop_b"))),[correct])
        with self.assertRaises(ValueError):
            list(options("wide",["a"],base,test,3,("compatible","drop_a")))
        self.assertEqual(model(bundled="wide"),"bundled")
        with self.assertRaises(ValueError):
            model(bundled="wide",compatible=True)
        with self.assertRaises(ValueError):
            model(bundled="bad")

    def test_legacy_claim_cannot_authorize_bundles(self):
        original=read_document(ROOT/"tests/fixtures/agreement.tel")
        doc=upgrade(original,"test.013")
        self.assertEqual(doc["extensions"],original["extensions"])
        self.assertEqual(validate(doc),doc)
        doc["extensions"][0]["combined"]=doc["extensions"][0]["compatible"]
        with self.assertRaisesRegex(ValueError,"co-insertion"):
            validate(doc)
        original["extensions"][0]["combined"]=original["extensions"][0]["compatible"]
        with self.assertRaises(ValueError):
            validate(original)


if __name__=="__main__":
    unittest.main()
