"""Reject unsupported interpretations and verify closed-form scalar queries."""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from tibo.assembly_science import binary_tree,case,AREA,CASES,round_checks
from tibo.systematics.joint_review import accepts
from tibo.systematics.insertion import PRIMARY
from tibo.systematics import DATA,rows
from tibo.schema import collections_for,TYPES,VERSION
from tibo.validate import read
from tibo import ROOT


class Assemblies(TestCase):
    def test_versioned_types(self):
        self.assertNotIn("assemblies",collections_for("0.14.0"))
        self.assertEqual(collections_for("0.15.0")["assemblies"],"assembly")
        self.assertEqual(collections_for(VERSION)["spectra"],"spectrum")
        self.assertIn("control",TYPES["spectrum"]["required"])

    def test_records(self):
        with TemporaryDirectory() as d:
            f=Path(d)/"local.nwk"
            def parse(s):
                f.write_text(s+"\n")
                return binary_tree(f,"abc")
            t=parse("(((x3,x2),x1),x4);")
            self.assertEqual(t.n(t.mrca(["b","c"])),2)
            for s in ("((x3,x2,x1),x4);","(((x3,x2),x3),x4);","(((x3,x2),x1),x5);",
                      "(((x3,x2),x1),x4)","(((x0,x2),x1),x4);","((,x1),x4);",
                      "(((x3,x2),x01),x4);","((x3,x1),x4);"):
                with self.assertRaises(ValueError):
                    parse(s)

    def test_no_ratio_roundoff(self):
        items=[dict(kind="interval",lower="0",upper="3/5"),dict(kind="tie",lower="3/5",upper="3/5"),
               dict(kind="interval",lower="3/5",upper="infinity")]
        for i,d in enumerate((-1,0,1)):
            value=Fraction(3,5)+Fraction(d,10**50)
            self.assertEqual([j for j,r in enumerate(items) if accepts(r,value)],[i])

    def test_tampered_objectives(self):
        from types import SimpleNamespace
        panels=["loci."+s for s in PRIMARY]
        sources={s:[] for s in panels}
        v=case(AREA/"g10",CASES[0],panels)
        p={k:ROOT/f["file"] for k,f in v["files"].items()}
        run=read(p["summary"])
        counts=read(p["consensus"])
        for k,delta in [("last",1),("tested",-1),("moves",2),("first",4)]:
            with self.assertRaisesRegex(ValueError,"incorrect trajectory"):
                round_checks(v,p,{**run,k:run[k]+delta},counts,sources,SimpleNamespace())
        bad=deepcopy(run)
        bad["weights"]["chen"]=2
        with self.assertRaisesRegex(ValueError,"weighting"):
            round_checks(v,p,bad,counts,sources,SimpleNamespace())

    def test_one_entry_witnesses(self):
        from tibo.spectrum_science import records,certified
        from tibo.systematics.common import Profile
        area=DATA/"marine/g10"/CASES[0]
        files={k:DATA/"diagnoses/stratiotes"/(k+".tsv") for k in ("single","certificate","offshoots")}
        profile=Profile(records(area/"profile.tsv"))
        obs={r["unit"]:int(r["state"]) for r in rows(area/"coding.tsv")
             if r["field"]=="marine" and r["scope"]=="all"}
        v=dict(key=CASES[0],positive=28,coded=138,singleEntryExits=11)
        certified(v,profile,obs,files)
        with self.assertRaisesRegex(ValueError,"unproven"):
            certified(dict(v,singleEntryExits=10),profile,obs,files)
