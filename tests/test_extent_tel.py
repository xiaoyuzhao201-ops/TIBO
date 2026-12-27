"""Adversarial TEL 0.4 checks on an independent four-unit synthetic bundle."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import unittest

from tibo import ROOT, VERSION
from tibo.study_schema import KINDS
from tibo.extended import run_model
from tibo.notation import decode,encode,read_document
from tibo.research import upgrade,verify_resources
from tibo.store import connect,export,ingest,trace
from tibo.systematics import check_file,rows,tsv
from tibo.validate import validate

FIX = ROOT/"tests/fixtures"


class ExtentTEL(unittest.TestCase):
    def setUp(self):
        self.d=read_document(FIX/"joint.tel")
        self.extent=self.d["extents"][0]
        self.model=next(r for r in self.d["reconstructions"] if r["id"]=="toy.joint")

    def test_legacy_fields(self):
        for old in (6,7,8):
            d=read_document(ROOT/f"data/history/r20261226.{old}.tel.json.gz")
            u=upgrade(d,"upgrade.04")
            self.assertEqual(u,{**d,"release":"upgrade.04","tel":VERSION,"extents":[],"ensembles":[],"inferences":[],"extensions":[],"assemblies":[],"spectra":[],
                              **{key:[] for key in KINDS}})
            self.assertEqual(d,decode(encode(d)))
        self.d["tel"]="0.3.0"
        with self.assertRaises(ValueError):
            validate(self.d)

    def test_query_and_provenance(self):
        self.assertEqual(self.d,decode(encode(self.d)))
        self.assertEqual(verify_resources(self.d,Path("."))["tree.world"],4)
        res=run_model(self.d,"toy.joint",Path("."))
        self.assertEqual(res["possible"],[(1,0)])
        self.assertEqual(res["settings"]["basic"]["unknown"],2)
        with connect(":memory:") as db:
            ingest(db,self.d)
            self.assertEqual(export(db,"test.004"),self.d)
            self.assertTrue({"matrix","extent","consensus","input","reference"}<=
                            {r["role"] for r in trace(db,"test.004","toy.joint")})

    def test_globally_typed_links(self):
        for owner,key,value in ((self.extent,"settings",[{**self.extent["settings"][0],"key":"all"}]),
                                (self.extent,"consensus","tree.demo"),(self.extent,"recordCount",7),
                                (self.extent,"reference","tree.world"),(self.extent,"file","../e.tsv"),
                                (self.model,"file","C:/joint.tsv"),(self.model,"extent","tree.demo"),
                                (self.model,"matrices",["tree.demo"]), (self.model,"costs",[[0,1],[0,0]])):
            before=owner[key]
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):
                owner[key]=value
                validate(self.d)
            owner[key]=before

    def test_tampered_tables_with_new_digests(self):
        for index,base,path_key,digest_key,change in [
            (0,"extent","registryFile","registryDigest",dict(record="ry")),
            (0,"extent","registryFile","registryDigest",dict(focal="zZ")),
            (3,"extent","registryFile","registryDigest",dict(unit="uz")),
            (0,"extent","file","digest",dict(must="sy,sy")),
            (0,"extent","file","digest",dict(may_only="sy")),
            (0,"extent","file","digest",dict(must="sy",must_n=1,may_n=2)),
            (3,"extent","file","digest",dict(must="",must_n=0,may_n=0)),
            (4,"extent","file","digest",dict(may_only="",may_n=2)),
            (0,"model","file","digest",dict(id="bad")),
            (2,"model","file","digest",dict(record="sy")),
            (3,"model","file","digest",dict(sample="ux")),
            (3,"model","file","digest",dict(sample="alien")),
        ]:
            with self.subTest(index=index,base=base,change=change), TemporaryDirectory() as temp:
                d=deepcopy(self.d)
                item=d["extents"][0] if base=="extent" else next(x for x in d["reconstructions"] if x["id"]=="toy.joint")
                root=Path(temp)
                shutil.copytree(FIX/"toy",root/"tests/fixtures/toy")
                file=root/item[path_key]
                seq=list(rows(file))
                seq[index].update(change)
                file.write_text(tsv(seq))
                item[digest_key]=check_file(file)
                validate(d)
                with self.assertRaises(ValueError):
                    verify_resources(d,root)

    def test_conditional_margins_cannot_be_promoted(self):
        # Mark sw as a conditional member at a terminal with no coalesced record.
        # With only one setting it must then be a stable member, violating the roster.
        with TemporaryDirectory() as temp:
            root=Path(temp)
            shutil.copytree(FIX/"toy",root/"tests/fixtures/toy")
            f=root/self.extent["file"]
            seq=list(rows(f))
            for i in (0,4):
                seq[i].update(must="sw,sy,sz",must_n=3,may_only="")
                seq[i+1].update(must="sw",must_n=1,may_n=1)
            f.write_text(tsv(seq))
            self.extent["digest"]=check_file(f)
            with self.assertRaisesRegex(ValueError,"stable unit"):
                verify_resources(self.d,root)
