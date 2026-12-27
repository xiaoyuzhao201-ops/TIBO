from collections import Counter
from pathlib import Path
import unittest
from tibo import ROOT
from tibo.catalog import assemble, EXTRA
from tibo.graph import Tree
from tibo.sensitivity import scan, summary, restrict
from tibo.store import connect, export, ingest


class Corpus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = assemble()
        cls.trees = {x["id"]: Tree(cls.d,x["id"]) for x in cls.d["trees"]}
        cls.cases = scan(cls.d)

    def test_literature_only(self):
        self.assertFalse(self.d["changes"])
        self.assertTrue(all(x["knowledge"]!="A" for x in self.d["events"]))
        self.assertFalse(any(x["predicate"]=="causes" for x in self.d["relations"]))
        self.assertEqual({t["id"] for t in self.d["taxa"]},set().union(*(t.tips.keys() for t in self.trees.values())))
        self.assertEqual(Counter(x["value"] for x in self.d["observations"] if x["trait"]=="fama"),
                         {"unavailable":2,"reported_absent":1})

    def test_sampling(self):
        sizes = {k:len(v.tips) for k,v in self.trees.items()}
        self.assertEqual(sizes,dict(ma10=10, ma07=7,pa14=14,pa70=70,ch18=18,h0=3,h1=3,h2=3))
        a,b = self.trees["ma10"],self.trees["ma07"]
        self.assertEqual(a.tips.keys()-b.tips.keys(),EXTRA)
        self.assertEqual({frozenset(v & b.tips.keys()) for v in a.below.values()}-{frozenset()},set(b.below.values()))
        self.assertEqual(b.project("ma07.four",a)[0],"ambiguous")
        self.assertEqual(a.project("ma10.s05",b)[0],"uninformative")
        self.assertEqual(self.trees["h0"].project("h0.pair",self.trees["h1"])[0],"conflict")
        self.assertEqual(a.mrca(["s03","s04"]),"ma10.pz")

    def test_times(self):
        pa = self.trees["pa14"]
        self.assertEqual([round(x["estimate"],1) for x in pa.nodes[pa.root]["times"]],[144.9,220.4])
        ch = self.trees["ch18"]
        time = ch.nodes[ch.root]["times"][0]
        self.assertEqual([round(time[k],2) for k in ["younger","estimate","older"]],[119.33,135.73,153.93])
        self.assertEqual(time["interval"],"HPD95")
        for n in pa.order:
            metrics = {x["measure"]:x["value"] for x in self.d["metrics"] if x["target"]==n}
            if pa.children[n]:
                self.assertAlmostEqual(sum(metrics["q"+i] for i in "123"),1)

    def test_observed_zero_metric(self):
        ms={x["measure"]:x["value"] for x in self.d["metrics"] if x["target"]=="h0.pair"}
        self.assertEqual((ms["BS"],ms["LPP"],ms["QC"]),(0,0.99,-0.24))

    def test_conditional_ambiguity(self):
        self.assertEqual(len(self.cases),72)
        self.assertEqual(sum(c["enumerated"] for c in self.cases),10368)
        eq = [c for c in summary(self.cases) if c["root"]==0 and c["gain"]==c["loss"]]
        self.assertEqual(eq[0]["gains_losses_count"],"1/1x1")
        self.assertEqual(eq[-1]["gains_losses_count"],"2/1x1 3/0x1")
        self.assertEqual([x["ties"] for x in eq],[1,3,3,3,2,2,2,2])

    def test_sql_roundtrip(self):
        with connect(":memory:") as db:
            ingest(db,self.d)
            self.assertEqual(export(db,self.d["release"]),self.d)
            self.assertEqual(db.execute("select count(*) from branches").fetchone()[0],240)
