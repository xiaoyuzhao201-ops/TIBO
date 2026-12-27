"""Guard against false replication and changes to the coverage denominator."""
import unittest
from copy import deepcopy
from tibo.systematics.paired import (PANELS,DIR,rows,GENE_TEXT,coerce,check_locus,
                                      square,compare,check_file,summaries,SAMPLE_TEXT)
from tibo.systematics.treatments import reduce_to,comparison,report
from tibo.validate import read


class Matched(unittest.TestCase):
    def test_raw_roster(self):
        loci=[coerce(r,GENE_TEXT) for r in rows(DIR/"raw"/"loci.tsv")]
        samples=[coerce(r,SAMPLE_TEXT) for r in rows(DIR/"raw"/"materials.tsv")]
        self.assertEqual(len(loci),353)
        self.assertEqual(len(samples),7401)
        for r in loci:
            check_locus(r)
        stats=read(DIR/"raw"/"summary.json")
        stats.pop("inputs")
        self.assertEqual(summaries(loci,samples),stats)
        self.assertEqual(stats["observations"]["both"],1932235)
        self.assertEqual(stats["no_conflicts"],0)
        self.assertEqual(stats["same_presence"],2)

    def test_inconsistent(self):
        r=coerce(next(rows(DIR/"raw"/"loci.tsv")),GENE_TEXT)
        for name in ("conditional_same","quartets","conflict","tips","common","z_unique"):
            with self.assertRaises(ValueError):
                check_locus(dict(r,**{name:r[name]+1}))
        box={k:dict(r) for k in PANELS}
        square(box)
        for k,name in (("z24","conflict"),("z24cut","same"),("z24retained","unresolved"),
                       ("z24","k_sha256"),("z24retained","kew_paired")):
            bad=deepcopy(box)
            bad[k][name]="x" if name.endswith("sha256") else r[name]+1
            with self.assertRaises(ValueError):
                square(bad)

    def test_conflict_only_becomes_unresolved(self):
        a=dict(locus="X",tips=5,quartets=5,same=3,conflict=2,unresolved=0)
        b={**a,"conflict":0,"unresolved":2}
        r=compare(a,b)
        self.assertEqual(r["conditional_direction"],1)
        self.assertEqual(r["change_same"],0)
        self.assertAlmostEqual(r["change_conditional"],.4)
        self.assertEqual(r["unresolved_gain"],2)

    def test_common_callable_set(self):
        part="1,1,1,1,1,0,0,0;1,1,1,1,0,0,1,0;1,1,1,1,1,0,0,0"
        self.assertEqual(reduce_to(part,"1*."),("0.5","0","0"))
        self.assertEqual(reduce_to(part,"..."),("","",""))
        self.assertEqual(reduce_to(part,"..1"),("1","1",""))
        with self.assertRaises(ValueError):
            reduce_to("1,1,1,0,0,0,0,0","1")
        def row(n,p,m):
            return dict(node="z",q_ab=p,decisive=n,strict_mean=m,strict_after_any_one="0")
        x,y=row(3,"0.666666666666667","1"),row(2,"0.5","0")
        r=comparison([x,x,y,y],[part,part],"13.")
        self.assertEqual((r["joint"],r["covered"],r["joint_majority_raw"]),(2,3,"0"))
        self.assertAlmostEqual(float(r["coverage_raw"]),-1/6)
        self.assertEqual(float(r["interaction"]),0)
        stat=report([r])["transitions"]["raw_final"]
        self.assertEqual((stat["majority"]["lost"],stat["joint_majority"]["lost"]),(1,0))
        with self.assertRaises(ValueError):
            comparison([x,x,y,{**y,"strict_mean":"1"}],[part,part],"13.")
