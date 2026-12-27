"""Read-only checks for single-target quartet comparisons. No source data needed."""
import unittest
from tibo.systematics.transfer import parse_graph,single,association,shares


class Comparison(unittest.TestCase):
    def setUp(self):
        self.tree=parse_graph("((1,2),3,(4,5));",6)
        self.direct={i:i for i in range(1,6)}

    def test_self_and_star(self):
        star=parse_graph("(1,2,3,4,5);",6)
        for i in self.direct:
            expected=dict(both=True,left=True,right=True,common_references=4)
            self.assertEqual(single(self.tree,self.tree,i,i,self.direct),dict(**expected,**association(4,4,0,0)))
            self.assertEqual(single(self.tree,star,i,i,self.direct),dict(**expected,**association(4,0,0,4)))

    def test_distinct_targets(self):
        right=parse_graph("((1,3),(4,5),2);",5)
        cell=single(self.tree,right,1,1,{i:i for i in range(2,6)})
        self.assertEqual((cell["same"],cell["conflict"],cell["unresolved"]),(2,2,0))
        remap=parse_graph("((4,2),(1,3),5);",5)
        self.assertEqual(single(self.tree,remap,1,4,{2:2,3:5,4:1,5:3})["same"],4)

    def test_missing_not_star(self):
        other=parse_graph("(6,(1,3),5);",6)
        empty=single(self.tree,other,2,2,self.direct)
        self.assertFalse(empty["both"])
        self.assertTrue(empty["left"])
        self.assertNotIn("unresolved",empty)
        zero=single(self.tree,other,1,1,self.direct)
        self.assertEqual(zero["opportunities"],0)
        self.assertTrue(zero["both"])

    def test_malformed(self):
        for bad in ("(1,2,2);","(1,2);","(1,2,6);"):
            with self.subTest(t=bad),self.assertRaises(ValueError):
                parse_graph(bad,5)
        with self.assertRaises(ValueError):
            single(self.tree,self.tree,1,1,{2:2,3:2})
        with self.assertRaisesRegex(ValueError,"number"):
            association(5,1,2,3)

    def test_rate_denominators(self):
        r=dict(loci=2,informative=1,opportunities=10,same=4,conflict=4,unresolved=2,
               pooled="0.4000000000",star_rate="0.2000000000",resolved="0.5000000000",
               mean="0.2500000000",mean_resolved="0.5000000000")
        shares(r)
        for k,v in (("pooled",r["resolved"]),("same",-1),("loci",0),("informative",3),("mean","1.10")):
            with self.subTest(field=k),self.assertRaises(ValueError):
                shares({**r,k:v})


if __name__=="__main__":
    unittest.main()
