import unittest
from tibo import ROOT
from tibo.notation import read_document
from tibo.research import assemble_current
from tibo.timeline import timeline
from tibo.validate import validate


class Chronology(unittest.TestCase):
    def setUp(self):
        d=self.d=read_document(ROOT/"tests/fixtures/modern.tel")
        for x,y,p in [("ax","bx","simultaneous"),("bx","ay","precedes"),("ay","cz","precedes")]:
            d["relations"].append(dict(d["relations"][0],id="rel."+x,predicate=p,**{"from":x,"to":y}))

    def add(self,key,event,kind,method="test",**bounds):
        self.d["temporal"].append(dict(id=key,subject=event,method=method,evidence=["test.line"],
                                       unit="Ma",kind=kind,**bounds))

    def test_order_and_bounds(self):
        self.add("upper","ax","maximum",older=22)
        self.add("lower","cz","minimum",younger=8)
        report=timeline(validate(self.d))
        self.assertEqual(report["events"]["ax"]["simultaneous"],["bx"])
        self.assertEqual(report["events"]["ax"]["younger"],["ay","cz"])
        middle=report["events"]["ay"]["bounds_by_method"]["test"]
        self.assertEqual(middle["younger"],dict(age=8,open=True,sources=["lower"]))
        self.assertEqual(middle["older"],dict(age=22,open=True,sources=["upper"]))
        self.assertFalse(report["inconsistent_methods"])

    def test_strict_conflict_and_distinct_models(self):
        self.add("upper","ax","maximum",older=22)
        self.add("lower","cz","minimum",younger=22)
        self.add("other","ax","minimum",method="alternative",younger=99)
        self.assertEqual(timeline(validate(self.d))["inconsistent_methods"],["test"])
        self.d["temporal"][-2]["method"]="alternative"
        self.assertFalse(timeline(validate(self.d))["inconsistent_methods"])

    def test_mixed_time_evidence(self):
        d=assemble_current()
        t=timeline(d,"ma10","s04")
        self.assertEqual(t["path"]["stem"],["e05","e06"])
        self.assertEqual(t["events"]["e05"]["estimates"][0]["interval"],"CI90")
        self.assertFalse(t["events"]["e05"]["bounds_by_method"])
        self.assertEqual(t["events"]["e09"]["explicitly_unordered"],["e08"])
        self.assertNotIn("ath.change",t["events"])
        with self.assertRaises(ValueError):
            timeline(d,"ma10")

    def test_no_line_break_in_identifier(self):
        self.d["release"]+="\n"
        with self.assertRaises(ValueError):
            validate(self.d)
