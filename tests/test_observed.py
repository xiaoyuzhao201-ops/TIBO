"""Exercise the coverage reduction, the raw numbering and the independent vote gates."""
from itertools import combinations
import sys
import unittest
from tibo import ROOT
from tibo.subset_science import induced,manifest,ordinals,declaration
from tibo.systematics.tree import Index
from tibo.systematics.observed import grade
sys.path.insert(0,str(ROOT/"tools"))
from restrict_loci import restrict


class Coverage(unittest.TestCase):
    def test_all_subsets_at_root(self):
        # Root of degree three, with two long nested stems.
        raw="((1,(4,2)),(6,(7,8)),(5,3));"
        cases=0
        for n in range(3,9):
            for subset in combinations(range(1,9),n):
                labels={k:i for i,k in enumerate(reversed(subset),1)}
                counts=[0]*9
                pruned=induced(raw,labels,counts)
                self.assertEqual(pruned,restrict(raw,labels))
                self.assertEqual(counts,[0]+[1]*8)
                entry=manifest("m1",pruned,n-1)
                self.assertEqual((entry["tips"],entry["external"],entry["blank"]),(n,1,n-3))
                cases+=1
        self.assertEqual(cases,219)

    def test_exterior_and_absent_sides(self):
        for raw,terms,expected in [
            ("(1,(2,3),4);",[1,2,3],"(1,2,3);"),
            ("((1,2),(3,4),5);",[1,2,3,4],"(1,2,(3,4));"),
            ("(((1,2),(3,4)),5,6);",[1,2,3,4],"(1,2,(3,4));"),
            ("((1,2),(3,4),5);",[2,3,5],"(2,3,5);")]:
            seen=[0]*7
            self.assertEqual(induced(raw,{k:k for k in terms},seen),expected)
        for terms in ([1],[1,3],[]):
            with self.assertRaises(ValueError):
                induced("(1,2,3);",{k:k for k in terms},[0]*4)

    def test_ordinals_follow_original(self):
        def star(items):
            return Index([dict(id="r",sample="",parent=""),
                          *(dict(id=s,parent="r",sample=s) for s in items)])
        old=star("dcab")
        self.assertEqual(ordinals(old,star("bad")),list("dab"))
        for bad in ("dcab","cx"):
            with self.assertRaises(ValueError):
                ordinals(old,star(bad))

    def test_unsafe_coverage_and_nested_reduction(self):
        common=dict(format="local-quartets-1",locusCount=3,externalCount=1)
        whole=dict(sampleCount=5,id="a")
        tree=dict(sampleCount=4,uses=["a"],scope="derived")
        def check(path,source=common):
            entry=dict(**common,coverage=dict(file=path),files={"x":dict(file="existing")})
            declaration(entry,source,tree,whole)
        check("data/list.tsv")
        with self.assertRaises(ValueError):
            check("data/list.tsv",dict(**common,selectedFrom="source"))
        for path in ["/abs","../outside","folder/../another","existing","a//b","x\\y",""]:
            with self.assertRaises(ValueError):
                check(path)

    def test_pooled_and_equal_weight_must_both_pass(self):
        base=dict(x_decisive="3",x_strict_after_any_one="1",x_strict_mean="1",x="robust",
                  x_quartets_ab="6",x_quartets_ac="5",x_quartets_bc="5",x_pooled="better")
        self.assertTrue(grade(base,"x"))
        self.assertFalse(grade(dict(base,x_quartets_ab="5",x_pooled="tie"),"x"))
        self.assertFalse(grade(dict(base,x_quartets_ab="4",x_pooled="worse"),"x"))
        self.assertFalse(grade(dict(base,x_strict_after_any_one="0",x="majority"),"x"))
        with self.assertRaises(ValueError):
            grade(dict(base,x_decisive="0"),"x")
