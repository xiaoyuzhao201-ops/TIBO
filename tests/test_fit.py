"""Restricted topology searches, deletion ties and immutable record links."""
from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources
from tibo.store import connect,export,ingest,trace
from tibo.systematics import check_file
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


class FitTEL(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(FIX/"fit.tel")

    def test_fit_and_ties(self):
        doc=self.doc
        self.assertEqual(doc,decode(encode(doc)))
        result=verify_resources(doc)
        self.assertEqual(result["test.fit"],4)
        self.assertEqual(result["test.recount"],4)
        with connect(":memory:") as db:
            ingest(db,doc)
            self.assertEqual(export(db,"test.007"),doc)
            self.assertEqual({r["role"] for r in trace(db,"test.007","test.fit")},
                             {"ensemble","reference","screened","direct","recountOf"})

    def test_structure_and_dependencies(self):
        for field,bad in (("ensemble","toy.loci"),("screened","tree.demo"),("comparisons",["fit.binary"]),
                ("solutions",2),("pivot",3),("pivot",5),("clusters",4),("partitions",2),("score",4)):
            d=deepcopy(self.doc)
            d["inferences"][0][field]=bad
            with self.subTest(field=field),self.assertRaises(ValueError):
                validate(d)
        for field,bad in (("recountOf","test.recount"),("externalCount",2),("reference","tree.binary")):
            d=deepcopy(self.doc)
            d["ensembles"][-1][field]=bad
            with self.subTest(field=field),self.assertRaises(ValueError):
                validate(d)
        d=deepcopy(self.doc)
        d["inferences"][0]["files"]["weights"]["file"]="../weights.tsv"
        with self.assertRaises(ValueError):
            validate(d)

    def test_inconsistent_proofs_despite_updated_hash(self):
        with TemporaryDirectory() as tmp:
            tmp=Path(tmp)
            shutil.copytree(FIX/"toy",tmp/"tests/fixtures/toy")
            verify_resources(self.doc,tmp)
            for name,before,after in (
                    ("weights","3\t\t0\t1\t2","3\t\t0\t1\t1"),
                    ("weights","3\t\t0\t1\t2","3\t\t0\t0\t2"),
                    ("weights","4\t\t0\t2\t1\t1\t0","4\t\t0\t2\t1\t1\t1"),
                    ("weights","5\t\t4\t1\t1\t0","5\t\t4\t1\t1\t1"),
                    ("deletions","omit.g2\t3","omit.g2\t1"),
                    ("fitted","g1\t1\t1","g1\t1\t2"),
                    ("branches","CFFC","CCFF"),
                    ("branches","CFFC","FFFF"),
                    ("deviations","omit.g1\t4","omit.g1\t2"),
                    ("deviations","omit.g1\t4\t\t0\t1","omit.g1\t4\t\t0\t2")):
                d=deepcopy(self.doc)
                spec=d["inferences"][0]["files"][name]
                p=tmp/spec["file"]
                body=p.read_bytes()
                self.assertIn(before.encode(),body)
                p.write_bytes(body.replace(before.encode(),after.encode(),1))
                spec["digest"]=check_file(p)
                with self.subTest(file=name,change=after),self.assertRaises(ValueError):
                    verify_resources(d,tmp)
                p.write_bytes(body)

    def test_unstable_split_cannot_be_carried_through(self):
        raw,screened=self.doc["genealogies"][-2:]
        for field in ("treeFile","treeDigest","nodeCount"):
            screened[field]=raw[field]
        validate(self.doc)
        with self.assertRaisesRegex(ValueError,"not forced"):
            verify_resources(self.doc)
