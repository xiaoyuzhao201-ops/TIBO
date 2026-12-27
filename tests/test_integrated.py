"""Small, data-independent tests for classification lookup and after-the-fact label tests."""
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

from tibo.systematics import check_file
from tibo.systematics.tree import Index
from tibo.systematics.integrated import annotated,comparison
from tibo.systematics.compare import signature
from tibo.systematics.domain_query import check,verified
from tibo.systematics.label_sensitivity import optimize,diagnostic
from tibo.systematics.compatibility import combine,maximal


def index():
    return Index(dict(id=k,parent=p,sample=k if k.islower() else "")
                 for k,p in zip("RAaeBbcdf",["","R","A","A","R","B","B","B","R"]))


def label(unit,tag,mentions=None):
    return dict(unit=unit,lookup=unit,ref_family=tag,families=tag if mentions is None else mentions,
                ref_order="x",orders="x")


class TestIntegrated(unittest.TestCase):
    def classifications(self,*labels):
        reference=[dict(zh="",name=x,rank="family") for x in ("P","Q","Y","Z","?")]
        return {r["name"]:r for r in comparison(index(),list(labels),reference)}

    def test_status_without_voting(self):
        results=self.classifications(label("a","P"),label("e","P"),label("b","Q"),label("c","Q"),
                                     label("d","","Z,Y"),label("f","","Y"))
        self.assertEqual([r["status"] for r in results.values()],
                         ["full","projected","no_unanimous_label","no_unanimous_label","unseen"])
        self.assertEqual(results["Q"]["unknown"],1)
        self.assertEqual((results["Y"]["partial"],results["Y"]["disputed"]),(1,1))
        self.assertEqual(results["Z"]["disputed"],1)
        self.assertEqual(results["P"]["known"],4)
        self.assertEqual(self.classifications(label("a","P"),label("e","P"))["P"]["status"],"no_context")

    def test_soft_and_crossing(self):
        data=[label("a","Y"),label("b","P"),label("c","P"),label("d","Q"),label("e","Z"),label("f","Y")]
        ref=self.classifications(*data)
        self.assertEqual(ref["P"]["status"],"unresolved")
        self.assertEqual(ref["Q"]["status"],"singleton")
        self.assertEqual((ref["Y"]["status"],ref["Y"]["witness"],ref["Y"]["other"]),("crossing","A","e"))
        evidence={r["policy"]:r for r in diagnostic(index(),data,ref["Y"])}
        self.assertEqual(evidence["either"]["minimum"],1)
        self.assertEqual(evidence["other_only"]["required"],"e")
        self.assertEqual(evidence["target_only"]["solutions"],0)

    def test_minimum_and_ties(self):
        tree=index()
        self.assertEqual(tree.tips,list("aebcdf"))
        # Keep at least two marked tips. A contains one of each, the other two are in B.
        best=optimize(tree,0b001101,0b100010)
        self.assertEqual(best[:4],(1,2,0,0b11))
        self.assertEqual(optimize(tree,0b001101,0b100010,"target_only")[:4],(1,1,1,1))
        for target,other in [(2,6),(-1,0),(0,64)]:
            with self.assertRaisesRegex(ValueError,"invalid"):
                optimize(tree,target,other)
        self.assertIsNone(optimize(tree,1,2))

    def test_occurrence_derived_node_names(self):
        a,b=sorted(["tbu"+signature([m]) for m in ("first","second")])
        roster={"tbu"+signature([m]):dict(materials=m) for m in ("first","second")}
        root="tbg"+signature(["first","second"])
        tree=Index([dict(id=k,parent=root if k!=root else "",sample=k if k!=root else "",
                         units=n,occurrences=n,endpoint="") for k,n in [(root,2),(a,1),(b,1)]])
        self.assertEqual([r["kind"] for r in annotated(tree,roster)],["root","unit","unit"])
        roster[a]["materials"]="changed"
        with self.assertRaisesRegex(ValueError,"identity"):
            list(annotated(tree,roster))

    def test_manifest_and_limits(self):
        q=SimpleNamespace(info={"integrated":{"g10":{}},"inputs":{}})
        check(q,"g10",0,500)
        for values in [("g10",-1,1),("g10",0,0),("g10",0,501),("g999",0,1)]:
            with self.assertRaises(ValueError):
                check(q,*values)
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"copy"
            path.write_bytes(b"checked")
            from unittest.mock import patch
            with patch("tibo.systematics.domain_query.ROOT",Path(d)):
                q.info["inputs"]["copy"]=check_file(path)
                self.assertEqual(verified(q,path),path)
                path.write_bytes(b"different")
                with self.assertRaisesRegex(ValueError,"source mismatch"):
                    verified(q,path)

    def test_maximal_study_support(self):
        self.assertEqual(maximal([{1,2,4},{2,3,4},{5}]),{3:{2,4},4:{5}})
        wide={1,2,3,4,5}
        self.assertEqual(combine([[{1,3}],[{1,2}],[wide]])[0],{1})
        union,counts,failed=combine([[{1,3},{2,4}],[{1,2}],[wide]])
        self.assertEqual(union,{1,2})
        self.assertEqual((len(counts),failed),(2,0))
        with self.assertRaises(ValueError):
            combine([[]])
        with self.assertRaises(ValueError):
            maximal([set()])


if __name__=="__main__":
    unittest.main()
