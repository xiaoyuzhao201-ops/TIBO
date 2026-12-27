"""Published symbols, conflicts and finite-state reconstructions have different semantics."""
from collections import Counter
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil
import unittest

from tibo import ROOT
from tibo.plastome import Panel,FLAG,UNMARKED,GENES,HERE,MATRIX,TREE,trait,add
from tibo.categorical import Categorical
from tibo.research import citation,evidence


class PlastomeTest(unittest.TestCase):
    def setUp(self):
        self.p=Panel()
        self.doc={s:[] for s in ("sources","evidence","traits","lineages","matrices",
                   "events","hypotheses","genealogies","reconstructions")}
        add(self.doc,citation,evidence)

    def test_report_not_polarized(self):
        d=self.doc
        self.assertEqual(len(d["events"]),5)
        self.assertEqual({e["knowledge"] for e in d["events"]},{"B"})
        self.assertEqual(len(d["hypotheses"]),4)
        self.assertEqual(len(list(self.p.states())),41)
        self.assertEqual(Counter(v for row in self.p.flags.values() for v in row.values()),
                         {FLAG:55,UNMARKED:363})
        a=self.p.lookup("li23-inv6")
        self.assertEqual((a["anchor"],len(a["materials"])),("li23-n03-04",2))
        self.assertEqual(a["incoming"][0]["status"],"type_conflict")
        self.assertEqual(a["incoming"][0]["assigned_event"],"")
        b=self.p.lookup("Zostera marina")
        self.assertEqual(b["anchor"],self.p.lookup("NC_036014.1")["anchor"])
        self.assertEqual(b["conflicts"][0]["report"],"li23-claim9")
        self.assertEqual(b["materials"][0]["flagged"],0)
        self.assertEqual(self.p.lookup("li23-s39")["materials"][0]["assessed"],0)

    def test_states_and_model_sensitivity(self):
        d=self.doc
        matrix=Categorical(d["matrices"][0],{TREE:(self.p.tree,self.p.samples)},ROOT,{r["id"]:r for r in d["traits"]})
        results={m["id"]:matrix.infer(m) for m in d["reconstructions"]}
        self.assertEqual(len(results),44)
        self.assertTrue(all(r["matrix"]==MATRIX and len(r["observed_tips"])==38 for r in results.values()))
        self.assertTrue(all("li23-s39" not in r["nodes"] for r in results.values()))
        self.assertEqual([(results["model."+trait(g)+".equal"]["origins"][FLAG]["minimum"],
                           results["model."+trait(g)+".equal"]["origins"][FLAG]["maximum"])
                          for g in GENES],[(3,3),(2,3),(1,1),(3,3),(3,3),(3,3),(3,3),(1,2),(3,4),(2,2),(1,1)])

    def test_cell_crosswalk(self):
        with TemporaryDirectory() as td:
            folder=Path(td)/"panel"
            shutil.copytree(HERE,folder)
            f=folder/"cells.tsv"
            f.write_text(f.read_text().replace(FLAG,UNMARKED,1))
            with self.assertRaisesRegex(ValueError,"matrix coding"):
                Panel(folder)
