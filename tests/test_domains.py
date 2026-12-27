"""The synthetic example can be checked without published materials or a compiler."""
from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from tibo import ROOT,VERSION
from tibo.study_schema import KINDS
from tibo.domain_science import interval
from tibo.notation import decode,encode,read_document
from tibo.research import upgrade,verify_resources
from tibo.store import connect,ingest,export,trace
from tibo.systematics import check_file,rows,tsv
from tibo.validate import validate


class Domains(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(ROOT/"tests/fixtures/domains.tel")
        self.spec=self.doc["extensions"][0]

    def test_schema(self):
        self.assertEqual(self.doc,decode(encode(self.doc)))
        previous=read_document(ROOT/"tests/fixtures/tied.tel")
        self.assertEqual(upgrade(previous,"toy.up"),{**previous,"tel":VERSION,"release":"toy.up","extensions":[],"assemblies":[],"spectra":[],
                          **{key:[] for key in KINDS}})
        validate(previous)
        self.assertEqual(verify_resources(self.doc)["tree.plus"],4)
        with connect(":memory:") as db:
            ingest(db,self.doc)
            self.assertEqual(self.doc,export(db,self.doc["release"]))
            for key in ("toy.extension","tree.plus"):
                roles={x["role"] for x in trace(db,self.doc["release"],key)}
                self.assertTrue({"input","fit","anchor","panel","consensus"}<=roles,roles)

    def test_declaration(self):
        for delta in ({"fit":"fit.binary"},{"recordCount":5},{"panels":["toy.loci"]},
                      {"anchor":"fit.binary"},{"variants":self.spec["variants"][:1]},
                      {"conditioned":"tree.demo"},{"inputs":["tree.binary","tree.demo"]}):
            doc=deepcopy(self.doc)
            doc["extensions"][0].update(delta)
            with self.subTest(delta=tuple(delta)),self.assertRaises(ValueError):
                validate(doc)
        self.spec["files"]["registry"]["file"]="../outside.tsv"
        with self.assertRaisesRegex(ValueError,"unsafe"):
            validate(self.doc)

    def test_malformed_or_outside(self):
        for value in ("0","3-2","3,4","03","1,2-3","1-1","2,2","-1","1-18446744073709551616","2-5"):
            with self.subTest(value=value),self.assertRaises(ValueError):
                interval(value,4)
        self.assertEqual(interval("1-2,4",4),{1,2,4})
        self.assertEqual(interval("",4),set())

    def tamper(self,file,idx,field,value,message):
        with TemporaryDirectory() as d:
            base=Path(d)
            shutil.copytree(ROOT/"tests/fixtures/toy",base/"tests/fixtures/toy")
            f=base/file["file"]
            table=list(rows(f))
            self.assertNotEqual(table[idx][field],value)
            table[idx][field]=value
            f.write_text(tsv(table))
            file["digest"]=check_file(f)
            for variant in self.spec["variants"]:
                for entry in variant["files"].values():
                    if entry["file"]==file["file"]:
                        entry["digest"]=file["digest"]
            with self.assertRaisesRegex(ValueError,message):
                verify_resources(self.doc,base)

    def test_material(self):
        self.tamper(self.spec["files"]["registry"],4,"unit","ux","duplicate")

    def test_cardinality(self):
        self.tamper(self.spec["variants"][0]["files"]["choices"],0,"hull_n","2","position count")

    def test_position(self):
        self.tamper(self.spec["variants"][1]["files"]["choices"],0,"fixed_position","g","fixed position")

    def test_membership(self):
        self.tamper(self.spec["variants"][1]["files"]["bounds"],1,"d_min","0x0","inclusion bounds")

    def test_misreported_branch(self):
        self.tamper(self.spec["files"]["decisions"],1,"endpoint","DI,I","universal cluster")

    def test_unsupported_veto(self):
        self.tamper(self.spec["files"]["decisions"],1,"peer","crossing","peer comparison")

    def test_tied_tracebacks(self):
        self.spec["variants"][1]["files"]=deepcopy(self.spec["variants"][0]["files"])
        validate(self.doc)
        with self.assertRaisesRegex(ValueError,"repeated tied ingroup"):
            verify_resources(self.doc)
