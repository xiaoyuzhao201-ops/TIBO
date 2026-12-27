"""No unresolved quartet may be silently resolved, dropped or used as independent replication."""
from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT,VERSION
from tibo.study_schema import KINDS
from tibo.locus_science import parse_tree
from tibo.notation import read_document,encode,decode
from tibo.panel_science import archived
from tibo.research import upgrade,verify_resources
from tibo.store import connect,ingest,export,trace
from tibo.systematics import GEN,rows,check_file
from tibo.systematics.panels import summary,contraction,mark
from tibo.systematics.placement import screened
from tibo.systematics.tree import Index
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"
STAR=(1,1,1,1,0,0,0,1)
MISSING=(0,3,2,1,0,0,0,0)
FULL=(1,1,1,1,1,0,0,0)


class PanelCounts(unittest.TestCase):
    def test_missing_and_star(self):
        m=summary("n",[MISSING])
        self.assertEqual((m["q_u"],m["strict_mean"],m["states"]),("","","."))
        u=summary("n",[MISSING,STAR])
        self.assertEqual((u["states"],u["q_u"],u["gcf"],u["conditional_ab"],u["upper_ab"]),
                         (".?","1","0","","1"))
        self.assertEqual((u["strict_mean"],u["strict_after_any_one"],u["possible_mean_bound"]),(0,"",1))

    def test_partly_unresolved_is_not_a_full_split(self):
        r=summary("n",[STAR,FULL,(1,1,1,2,1,0,0,1)])
        self.assertEqual((r["states"],r["ab"],r["other"],r["partly_unresolved"]),("?1*",1,2,1))
        self.assertEqual((r["conditional_ab"],r["q_ab"],r["q_u"],r["strict_mean"]),("1","0.5","0.5",0))
        self.assertEqual(r["possible_after_any_one_bound"],1)
        self.assertEqual(r["upper_ab"],"1")

    def test_illegal_contractions(self):
        contraction(FULL,STAR)
        for a,b in [(STAR,FULL),(FULL,(1,1,1,1,0,1,0,0)),(FULL,MISSING),(MISSING,STAR)]:
            with self.assertRaises(ValueError):
                contraction(a,b)
        for x in [(1,0,2,1,0,0,0,1),(1,1,1,1,2,0,0,-1),(1,1,1,1,0,0,0)]:
            with self.assertRaises(ValueError):
                mark(x)

    def test_split_orientation_invariant(self):
        a,b,c=set(),set(),set()
        parse_tree("(1,2,(3,(4,5)));",5,a)
        parse_tree("((2,1),3,(5,4));",5,b)
        parse_tree("((1,2),3,4,5);",5,c)
        self.assertEqual(a,b)
        self.assertTrue(c<a)
        self.assertEqual(len(c),1)
        for x in ["(1,2);","(1,2,(3));","(1,1,3,4);","(1,2,3,4,6);","(1,2,3,4,5)1;"]:
            with self.assertRaises(ValueError):
                parse_tree(x,5,set())

    def test_chen_archive(self):
        initial=Index(rows(GEN/"chen.tsv.gz"))
        actual=Index(archived())
        self.assertEqual(initial.parent,actual.parent)
        self.assertEqual(initial.tips,actual.tips)
        self.assertEqual({k:actual.records[k]["LPP"] for k in initial.pre
                          if initial.records[k]["LPP"]!=actual.records[k]["LPP"]},
                         {"c22-node-36-43":"1","c22-node-39-41":"0.5"})
        self.assertEqual(set(screened("chen",actual).pre)-set(screened("chen",initial).pre),{"c22-node-36-43"})


class PanelTEL(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(FIX/"panels.tel")

    def test_stored(self):
        d=self.doc
        self.assertEqual(decode(encode(d)),d)
        self.assertEqual(verify_resources(d),{"panel.full":4,"panel.cut":4,"tree.demo":3,"tree.binary":3,"table":3})
        with connect(":memory:") as db:
            ingest(db,d)
            self.assertEqual(export(db,d["release"]),d)
            roles={r["role"] for r in trace(db,d["release"],"panel.cut.qu")}
            self.assertTrue({"direct","ensemble","reference","contractionOf"}<=roles)

    def test_upgrade(self):
        old=read_document(FIX/"loci.tel")
        self.assertEqual(upgrade(old,"test.u6"),{**old,"release":"test.u6","tel":VERSION,"inferences":[],"extensions":[],"assemblies":[],"spectra":[],
                          **{key:[] for key in KINDS}})
        self.doc["tel"]="0.5.0"
        with self.assertRaises(ValueError):
            validate(self.doc)

    def test_cycle_and_wrong_contraction(self):
        for k,v in (("contractionOf","panel.cut"),("contractionOf","tree.binary"),
                    ("locusCount",5),("externalCount",2)):
            d=deepcopy(self.doc)
            d["ensembles"][1][k]=v
            with self.assertRaises(ValueError):
                validate(d)
        d=deepcopy(self.doc)
        d["ensembles"][0]["contractionOf"]="panel.cut"
        del d["ensembles"][1]["contractionOf"]
        validate(d)
        with self.assertRaisesRegex(ValueError,"created a split"):
            verify_resources(d)

    def test_mixed_versions(self):
        d=deepcopy(self.doc)
        d["ensembles"][1]["format"]="local-quartets-1"
        del d["ensembles"][1]["contractionOf"]
        with self.assertRaisesRegex(ValueError,"unresolved fractions"):
            validate(d)
        m=next(m for m in self.doc["metrics"] if m["id"]=="panel.cut.qu")
        m["value"]=1.1
        with self.assertRaises(ValueError):
            validate(self.doc)
        m["value"]=0
        validate(self.doc)
        with self.assertRaisesRegex(ValueError,"wrong declared"):
            verify_resources(self.doc)

    def test_cross_reference_rejection(self):
        with TemporaryDirectory() as d:
            base=Path(d)
            shutil.copytree(FIX/"toy",base/"tests/fixtures/toy")
            # Rehash a modified topology. Tip count and resolution are intact
            # and all per-cell coverage checks still pass on their own.
            s=self.doc["ensembles"][1]["files"]["topologies"]
            f=base/s["file"]
            f.write_text(f.read_text().replace("((1,3),2,4)","((1,2),3,4)"))
            s["digest"]=check_file(f)
            with self.assertRaisesRegex(ValueError,"created a split"):
                verify_resources(self.doc,base)
