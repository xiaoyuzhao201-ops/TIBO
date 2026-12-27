"""Independent TEL 0.5 fixture, edge count semantics and bad resource rejection."""
from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT, VERSION
from tibo.study_schema import KINDS
from tibo.locus_science import parse_tree
from tibo.notation import read_document, encode, decode
from tibo.research import upgrade, verify_resources
from tibo.store import connect, export, ingest, trace
from tibo.systematics import check_file
from tibo.systematics.loci import mark,summary
from tibo.validate import validate

FIX=ROOT/"tests"/"fixtures"


class LocusSemantics(unittest.TestCase):
    def test_unknown_no_votes(self):
        r=summary("node",[(0,3,2,1,0,0,0)])
        self.assertEqual((r["states"],r["decisive"],r["gcf"],r["q_ab"],r["strict_mean"]),(".",0,"","",""))
        self.assertEqual(r["quartets_ab"],0)

    def test_observed_minority(self):
        r=summary("node",[(3,3,3,3,79,1,1),(1,1,1,1,0,1,0),(1,1,1,1,0,0,1),(1,1,1,0,0,0,0)])
        self.assertEqual((r["states"],r["strict_mean"],r["strict_after_any_one"],r["gcf"]),("*23.",0,0,"0"))
        self.assertGreater(float(r["pooled_q_ab"]),.9)
        self.assertLess(float(r["q_ab"]),1/3)
        self.assertEqual(float(r["min_without_one"]),0)

    def test_exact_boundary(self):
        tie=[(1,1,1,3,1,1,1),(1,1,1,3,2,0,1)]
        majority=tie+[(1,1,1,1,1,0,0)]
        self.assertEqual(summary("t",tie)["strict_mean"],0)
        self.assertEqual(summary("m",majority)["strict_mean"],1)
        self.assertEqual(summary("m",majority)["strict_after_any_one"],0)
        self.assertEqual(summary("o",majority[-1:])["strict_after_any_one"],"")
        self.assertEqual(summary("s",majority[-1:]*2)["strict_after_any_one"],1)

    def test_malformed_counts_and_newick(self):
        for counts in [(2,1,2,1,1,2,2),(1,1,1,1,2,-1,0),(1,1,1,0,1,0,0)]:
            with self.assertRaises(ValueError):
                mark(counts)
        for s in ["", "xx","(1,2);","(1,2,3,4);","((1,2),3,4)90;","(1,2,2);","(1,2,5);",
                  "(01,2,3);","(1,2,3)","(1,2,(3,4);","(1,2,3);(2,3,4);","(1,2,3):0.1;"]:
            with self.subTest(s=s),self.assertRaises(ValueError):
                parse_tree(s,4)
        self.assertEqual(parse_tree("((1,3),4,2);",4),{1,2,3,4})


class LociTEL(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(FIX/"loci.tel")
        self.e=self.doc["ensembles"][0]

    def test_roundtrip(self):
        self.assertEqual(self.doc,decode(encode(self.doc)))
        self.assertEqual(verify_resources(self.doc)["toy.loci"],4)
        with connect(":memory:") as db:
            ingest(db,self.doc)
            self.assertEqual(export(db,"test.005"),self.doc)
            self.assertTrue({"direct","ensemble","reference"}<={r["role"] for r in trace(db,"test.005","toy.gcf")})

    def test_old_version_unchanged(self):
        old=read_document(ROOT/"data/history/r20261226.9.tel.json.gz")
        self.assertEqual(upgrade(old,"upgrade.05"),{**old,"tel":VERSION,"release":"upgrade.05","ensembles":[],"inferences":[],"extensions":[],"assemblies":[],"spectra":[],
                          **{key:[] for key in KINDS}})
        self.assertEqual(old["tel"],"0.4.0")
        self.doc["tel"]="0.4.0"
        with self.assertRaises(ValueError):
            validate(self.doc)

    def test_invalid_declarations(self):
        for field,value in (("locusCount",0),("locusCount",1.5),("externalCount",-1),
                            ("reference","tree.demo"),("reference","joined")):
            d=deepcopy(self.doc)
            d["ensembles"][0][field]=value
            with self.subTest(field=field),self.assertRaises(ValueError):
                validate(d)
        for field,value in (("target","joined"),("ensemble","aa"),("measure","sCF"),("axis","position")):
            d=deepcopy(self.doc)
            next(m for m in d["metrics"] if m["id"]=="toy.gcf")[field]=value
            with self.subTest(field=field),self.assertRaises(ValueError):
                validate(d)
        for path in ("../input","/tmp/table","http://other","two\\parts","tests/../name"):
            d=deepcopy(self.doc)
            d["ensembles"][0]["files"]["evidence"]["file"]=path
            with self.assertRaises(ValueError):
                validate(d)
        self.doc["metrics"].append({**self.doc["metrics"][-1],"id":"dup"})
        with self.assertRaisesRegex(ValueError,"duplicate ensemble"):
            validate(self.doc)

    def test_metric_units(self):
        g=next(m for m in self.doc["metrics"] if m["id"]=="toy.gcf")
        self.assertAlmostEqual(g["value"],200/3)
        g["value"]=2/3
        validate(self.doc)
        with self.assertRaisesRegex(ValueError,"wrong declared"):
            verify_resources(self.doc)

    def test_missing_and_modified(self):
        with TemporaryDirectory() as tmp:
            tmp=Path(tmp)
            shutil.copytree(FIX/"toy",tmp/"tests/fixtures/toy")
            verify_resources(self.doc,tmp)
            for field,x,y in (("topologies","(1,2,4)","(1,2,3)"),
                              ("manifest","g1.tree","g2.tree"),("quartets","1,1,0,1","1,1,1,0"),
                              ("quartets","1,1,1,1,1,0,0","1,1,1,1,0,0,1"),
                              ("outgroups","4\tO","5\tO"),("evidence","12.1","11.1")):
                d=deepcopy(self.doc)
                spec=d["ensembles"][0]["files"][field]
                p=tmp/spec["file"]
                old=p.read_bytes()
                self.assertIn(x.encode(),old)
                p.write_bytes(old.replace(x.encode(),y.encode(),1))
                with self.assertRaisesRegex(ValueError,"changed ensemble"):
                    verify_resources(d,tmp)
                spec["digest"]=check_file(p)
                with self.subTest(field=field),self.assertRaises(ValueError):
                    verify_resources(d,tmp)
                p.write_bytes(old)
