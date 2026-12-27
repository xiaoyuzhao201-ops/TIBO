from copy import deepcopy
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT
from tibo.extended import run_model
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources
from tibo.store import connect,ingest,export
from tibo.systematics import check_file
from tibo.validate import validate

FIX=ROOT/"tests/fixtures"


class TipStates(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(FIX/"tip-states.tel")

    def test_missing_remains_unknown(self):
        d=self.doc
        self.assertEqual(d,decode(encode(d)))
        verify_resources(d)
        with connect(":memory:") as db:
            ingest(db,d)
            self.assertEqual(d,export(db,d["release"]))
        result=run_model(d,"model.tips")
        self.assertEqual((result["count"],result["cost"]),(2,1))
        self.assertEqual(result["nodes"]["zZ"],["off","on"])
        self.assertEqual(result["observed_tips"],["xX","yY"])
        self.assertEqual(result["edges"]["zZ"]["change"],"impossible")
        d["reconstructions"][-1]["root"]=["on"]
        validate(d)
        self.assertEqual(run_model(d,"model.tips")["count"],1)

    def test_general_domain(self):
        d=self.doc
        t=next(t for t in d["traits"] if t["id"]=="symbol")
        t["domain"].append("mixed")
        d["reconstructions"][-1].update(states=["mixed","on","off"],costs=[[0,1,1],[2,0,2],[3,3,0]])
        validate(d)
        result=run_model(d,"model.tips")
        self.assertEqual(result["cost"],2)
        self.assertEqual(result["count"],2)
        self.assertEqual(set(result["nodes"]["xroot"]),{"mixed","on"})

    def test_bad_model_or_scope(self):
        for key,value in (("states",["na","on"]),("states",["on","on"]),("states",["on","off","na"]),
                          ("root",["na"]),("costs",[[0,1],[0,0]]),("costs",[[0]])):
            d=deepcopy(self.doc)
            d["reconstructions"][-1][key]=value
            with self.subTest(field=key,bad=value),self.assertRaises(ValueError):
                validate(d)
        for key,value in (("anchor","not-an-edge"),("sampleCount",2)):
            d=deepcopy(self.doc)
            d["matrices"][-1][key]=value
            with self.subTest(field=key),self.assertRaises(ValueError):
                verify_resources(d)
        self.doc["tel"]="0.9.0"
        with self.assertRaises(ValueError):
            validate(self.doc)

    def test_no_silent_missing_or_mislabelled_cell(self):
        with TemporaryDirectory() as tmp:
            base=Path(tmp)
            shutil.copytree(FIX/"toy",base/"tests/fixtures/toy")
            d=self.doc
            spec=d["matrices"][-1]
            f=base/spec["file"]
            text=f.read_text()
            for old,new in (("row1",""),("off","not_in_domain"),("zZ","xX"),("zZ","alien"),
                            ("symbol","something_else"),("zZ\tsymbol\tna\trow3\n","")):
                f.write_text(text.replace(old,new))
                spec["digest"]=check_file(f)
                with self.subTest(bad=new),self.assertRaises(ValueError):
                    verify_resources(d,base)
