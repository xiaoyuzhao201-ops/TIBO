"""Validate order, topology, counts and both routes around a pruning diamond."""
from copy import deepcopy
import unittest

from tibo import ROOT
from tibo.locus_science import parse_tree,compare_inputs,compare_rows
from tibo.notation import read_document,encode,decode
from tibo.research import verify_resources
from tibo.store import connect,export,ingest,trace
from tibo.validate import validate

FIX=ROOT/"tests"/"fixtures"


def graph(s):
    splits=set()
    return ("g",parse_tree(s,10,splits),splits)


class Induced(unittest.TestCase):
    def setUp(self):
        self.d=read_document(FIX/"induced.tel")

    def test_diamond(self):
        d=self.d
        self.assertEqual(decode(encode(d)),d)
        counts=verify_resources(d)
        for title in ("full","cut","subset","both"):
            self.assertEqual(counts["panel."+title],4)
        with connect(":memory:") as db:
            ingest(db,d)
            self.assertEqual(export(db,"test.009"),d)
            self.assertTrue({"contractionOf","inducedFrom"}<={r["role"] for r in trace(db,"test.009","panel.both")})
        d["ensembles"].reverse()
        validate(d)
        self.assertEqual(verify_resources(d),counts)

    def test_malformed(self):
        for i,k,v in [(0,"inducedFrom","panel.both"),(2,"inducedFrom","tree.binary"),
                      (3,"inducedFrom","panel.subset"),(3,"externalCount",2)]:
            d=deepcopy(self.d)
            d["ensembles"][i][k]=v
            with self.subTest(i=i,k=k),self.assertRaises(ValueError):
                validate(d)
        self.d["tel"]="0.8.0"
        with self.assertRaises(ValueError):
            validate(self.d)

    def test_missing_tip_and_reroot(self):
        start=graph("((1,4),(6,2),5,7);")
        for reduced in ("((6,2),5,7,4);","((5,4),2,6);","(4,5,6,7);"):
            compare_inputs("inducedFrom",start,graph(reduced))
        for wrong in ("((4,6),5,7);","(2,4,5,6);","(4,5,9);"):
            with self.subTest(text=wrong),self.assertRaisesRegex(ValueError,"pruning"):
                compare_inputs("inducedFrom",start,graph(wrong))

    def test_increased_unresolved(self):
        start=("k",[(2,1,1,1,2,0,0,0)])
        compare_rows("inducedFrom",start,("k",[(1,1,1,1,1,0,0,0)]))
        for change in ((1,1,1,1,0,0,0,1),(1,1,1,1,0,1,0,0),(3,1,1,1,3,0,0,0)):
            with self.subTest(cell=change),self.assertRaisesRegex(ValueError,"pruning"):
                compare_rows("inducedFrom",start,("k",[change]))

    def test_wrong_parent_even_when_its_digest_is_correct(self):
        d=self.d
        d["ensembles"][2]["inducedFrom"]="panel.cut"
        validate(d)
        with self.assertRaisesRegex(ValueError,"pruning"):
            verify_resources(d)
