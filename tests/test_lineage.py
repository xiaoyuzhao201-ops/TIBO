"""Branch-bound reports cannot be promoted to taxon-wide substitutions."""
from copy import deepcopy
import unittest

from tibo import ROOT
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources
from tibo.store import connect,export,ingest,trace
from tibo.validate import validate


class LineageTEL(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(ROOT/"tests/fixtures/lineage.tel")

    def test_roundtrip_and_provenance(self):
        d=self.doc
        self.assertEqual(decode(encode(d)),d)
        verify_resources(d)
        with connect(":memory:") as db:
            ingest(db,d)
            self.assertEqual(export(db,"test.008"),d)
            result=trace(db,"test.008","toy.mark")
            self.assertEqual({r["role"] for r in result},{"lineage","genealogy","direct"})
            self.assertEqual(next(r for r in result if r["role"]=="direct")["records"][0]["equals"],"g2")

    def test_wrong_scope(self):
        for k,v in (("taxa",["tx"]),("organisms",["s1"]),("level",0),("knowledge","A"),
                    ("changes",["delta"]),("location","node"),("lineage","mixed")):
            d=deepcopy(self.doc)
            d["events"][-1][k]=v
            with self.subTest(k=k),self.assertRaises(ValueError):
                validate(d)
        d=deepcopy(self.doc)
        d["placements"].append({**d["placements"][0],"id":"p.mark","event":"toy.mark"})
        with self.assertRaises(ValueError):
            validate(d)
        d=deepcopy(self.doc)
        d["events"][-1]["lineage"]="joined"
        validate(d)
        with self.assertRaisesRegex(ValueError,"incoming"):
            verify_resources(d)

    def test_source_codes(self):
        d=deepcopy(self.doc)
        d["events"].append({**d["events"][-1],"id":"toy.twice"})
        with self.assertRaisesRegex(ValueError,"event code"):
            validate(d)
        d=deepcopy(self.doc)
        d["sources"].append({**d["sources"][0],"id":"test.unrelated"})
        d["events"][-1]["source"]="test.unrelated"
        with self.assertRaisesRegex(ValueError,"directly support"):
            validate(d)

    def test_selected_lines(self):
        for k,v in (("column","not_a_column"),("equals","g100"),("rows",2),("digest","f"*64)):
            d=deepcopy(self.doc)
            d["evidence"][-1]["records"][0][k]=v
            with self.subTest(k=k),self.assertRaises(ValueError):
                verify_resources(d)
        for v in ("../data.tsv","/data.tsv","test/../table.tsv","https://foo.tld/","test//x.tsv","./table.tsv"):
            d=deepcopy(self.doc)
            d["evidence"][-1]["records"][0]["file"]=v
            with self.subTest(path=v),self.assertRaisesRegex(ValueError,"unsafe"):
                validate(d)
