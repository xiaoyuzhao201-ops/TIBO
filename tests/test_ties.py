"""A fully tied quartet, its canonical view, and both conditional outcomes."""
from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT
from tibo.study_schema import KINDS
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources,upgrade
from tibo.store import connect,export,ingest,trace
from tibo.systematics import check_file
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


class TiedFits(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(FIX/"tied.tel")

    def test_full_tie_round_trip(self):
        d=self.doc
        self.assertEqual(d,decode(encode(d)))
        self.assertEqual(verify_resources(d)["test.fit"],4)
        with connect(":memory:") as db:
            ingest(db,d)
            self.assertEqual(export(db,"test.010"),d)
            self.assertEqual({r["role"] for r in trace(db,"test.010","test.fit")},
                             {"ensemble","reference","screened","direct","recountOf"})

    def test_old_spec_requires_unique_optimum(self):
        d=self.doc
        d["tel"]="0.9.0"
        with self.assertRaises(ValueError):
            validate(d)
        entry=d["inferences"][0]
        entry["format"]="quartet-search-1"
        for field in ("boundary","traceback","retention"):
            del entry[field]
        with self.assertRaisesRegex(ValueError,"nonunique"):
            validate(d)
        legacy=read_document(FIX/"fit.tel")
        legacy["tel"]="0.9.0"
        upgraded=upgrade(legacy,"upgraded.09")
        self.assertEqual(upgraded,{**legacy,"tel":upgraded["tel"],"extensions":[],"release":"upgraded.09","assemblies":[],"spectra":[],
                          **{key:[] for key in KINDS}})
        self.assertEqual(verify_resources(upgraded)["test.fit"],4)

    def test_screen_drops_tied_partition(self):
        raw,screened=self.doc["genealogies"][-2:]
        for field in ("treeFile","treeDigest","nodeCount"):
            screened[field]=raw[field]
        validate(self.doc)
        with self.assertRaisesRegex(ValueError,"not forced in every optimum"):
            verify_resources(self.doc)

    def test_reject_changes_with_materialized_hash(self):
        with TemporaryDirectory() as tmp:
            tmp=Path(tmp)
            shutil.copytree(FIX/"toy",tmp/"tests/fixtures/toy")
            for kind,src,dst in [
                    ("weights","5\t\t3\t2\t2\t1\t2\n5\t\t4\t1\t2\t1\t2",
                               "5\t\t4\t1\t2\t1\t2\n5\t\t3\t2\t2\t1\t2"),
                    ("weights","3\t\t0\t1\t2\t1\t1","3\t\t0\t1\t2\t1\t2"),
                    ("weights","5\t\t3\t2\t2\t1\t2","5\t\t3\t2\t2\t0\t2"),
                    ("deviations","complete\t3\tf\t1\t1\ncomplete\t4\t\t0\t1\n",""),
                    ("deviations","complete\t3\tf\t1\t1","complete\t3\tf\t1\t0"),
                    ("deviations","complete\t4\t\t0\t1","complete\t4\t\t1\t1"),
                    ("branches","-FF-","CFFC"),
                    ("deletions","complete\t4\t4\t2\t2\t0\t2","complete\t4\t4\t2\t2\t0\t1")]:
                d=deepcopy(self.doc)
                spec=d["inferences"][0]["files"][kind]
                p=tmp/spec["file"]
                original=p.read_text()
                self.assertIn(src,original)
                p.write_text(original.replace(src,dst,1))
                spec["digest"]=check_file(p)
                with self.subTest(field=kind,mutation=src),self.assertRaises(ValueError):
                    verify_resources(d,tmp)
                p.write_text(original)
