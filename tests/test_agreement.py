"""Two tied trees. Two different weak projections identify the same target together."""
import unittest
import shutil
from tempfile import TemporaryDirectory
from copy import deepcopy
from pathlib import Path
from tibo import ROOT,VERSION
from tibo.study_schema import KINDS
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources,upgrade
from tibo.store import connect,ingest,trace,export
from tibo.validate import validate
from tibo.systematics import check_file,tsv,rows


class StudyAgreement(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(ROOT/"tests/fixtures/agreement.tel")
        self.spec=self.doc["extensions"][0]

    def test_tie_and_withdrawals(self):
        self.assertEqual(decode(encode(self.doc)),self.doc)
        self.assertEqual(verify_resources(self.doc)["tree.maximal"],4)
        groups={g["id"]:g for g in self.doc["genealogies"]}
        self.assertEqual(groups["tree.plus"]["nodeCount"],5)
        self.assertEqual(groups["tree.maximal"]["nodeCount"],6)
        with connect(":memory:") as db:
            ingest(db,self.doc)
            release=self.doc["release"]
            self.assertEqual(export(db,release),self.doc)
            roles={r["role"] for r in trace(db,release,"tree.maximal")}
            self.assertTrue({"extension","compatible","consensus","input","panel","fit"}<=roles)

    def test_backward(self):
        legacy=read_document(ROOT/"tests/fixtures/domains.tel")
        new=upgrade(legacy,"new.example")
        self.assertEqual(new,{**legacy,"tel":VERSION,"release":"new.example","assemblies":[],"spectra":[],
                          **{key:[] for key in KINDS}})
        self.assertEqual(verify_resources(legacy),verify_resources(new))
        self.doc["tel"]="0.11.0"
        with self.assertRaises(ValueError):
            validate(self.doc)

    def test_structure(self):
        for field in ("compatible","agreement"):
            d=deepcopy(self.doc)
            del d["extensions"][0][field]
            with self.subTest(field=field),self.assertRaisesRegex(ValueError,"missing agreement"):
                validate(d)
        for key in ("trials","withdrawals"):
            d=deepcopy(self.doc)
            d["extensions"][0]["agreement"][key].pop()
            with self.subTest(field=key),self.assertRaisesRegex(ValueError,"incomplete agreement"):
                validate(d)
        self.spec["agreement"]["trials"][0]["files"]["bounds"]["file"]="../wrong"
        with self.assertRaisesRegex(ValueError,"unsafe agreement"):
            validate(self.doc)

    def alter(self,ref,row,k,value,message):
        with TemporaryDirectory() as d:
            tmp=Path(d).resolve()
            shutil.copytree(ROOT/"tests/fixtures/toy",tmp/"tests/fixtures/toy")
            table=tmp/ref["file"]
            records=list(rows(table))
            records[row][k]=value
            table.write_text(tsv(records))
            ref["digest"]=check_file(table)
            with self.assertRaisesRegex(ValueError,message):
                verify_resources(self.doc,tmp)

    def test_loss_of_distinct_ballot(self):
        self.alter(self.spec["agreement"]["trials"][0]["files"]["profiles"],0,"options_other","3",
                   "treatment profile")

    def test_wrong_compatible_bound(self):
        self.alter(self.spec["agreement"]["trials"][1]["files"]["bounds"],2,"i_min","0x0",
                   "inclusion bounds")

    def test_unverified_stability(self):
        self.alter(self.spec["agreement"]["files"]["stability"],0,"all_modes","9",
                   "incorrect sensitivity")

    def test_wrong_withdrawal(self):
        proof=self.spec["agreement"]
        proof["withdrawals"][0]["files"]["decisions"]=proof["files"]["decisions"]
        with self.assertRaisesRegex(ValueError,"unexpected universal group"):
            verify_resources(self.doc)


if __name__=="__main__":
    unittest.main()
