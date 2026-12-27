"""Synthetic controls plus regressions on public, paired nuclear observations."""
import unittest
from unittest.mock import patch
from collections import Counter
from tibo import atlas
from tibo.systematics import rows
from tibo.systematics.corroboration import FOLDER, SOURCES, criterion, direction
from tibo.systematics.materials import STUDIES
from tibo.systematics.registrations import Sources, pairings
from tibo.systematics.synthesis import unite
from tibo.systematics.tree import Index
from tibo.systematics.vouchers import collector_keys, links


def record(primary,secondary,run=""):
    return "example",dict(sample_accession=primary,secondary_sample_accession=secondary,run_accession=run)


class ArchiveTests(unittest.TestCase):
    def test_unknown_member_survives(self):
        c=Sources([record("SAMN1","SRS1","SRR1"),record("","SRS1","SRR2")])
        self.assertEqual(c.resolve({"run:SRR1","run:SRR2","run:SRR3"},"",False),
                         {"biosample:SAMN1","run:SRR3"})
        self.assertEqual(c.resolve(set(),"SRS1",True),{"biosample:SAMN1"})
        self.assertEqual(c.resolve(set(),"SRS1",False),set())
        self.assertFalse(c.resolve(set(),"SRS1-partial",True))

    def test_two_records_conflict(self):
        c=Sources([record("SAMN1","SRS1","SRR1"),record("SAMN2","SRS1","SRR2")])
        self.assertNotIn("sample:SRS1",c.alias)
        self.assertNotIn("run:SRR1",c.alias)
        self.assertIn("run:SRR2",c.conflicts)
        self.assertEqual(c.resolve({"run:SRR2"},"",False),{"run:SRR2"})
        with self.assertRaises(ValueError):
            Sources([record("SAMN1","XRS1","SRR1")])

    def test_singleton_competition(self):
        keys={s:{} for s in STUDIES}
        keys["kew4"]={"a":{"x"},"b":{"z"}}
        keys["nuclear"]={"c":{"x"},"d":{"x","q"},"e":{"z"}}
        ids={s:{t:t for t in k} for s,k in keys.items()}
        s,t,m=next(pairings(keys,"singleton",True))
        self.assertEqual((s,t,m),("kew4","nuclear",{"b":"e"}))
        index,units=unite(keys,ids,exact=True,singleton=True)
        self.assertEqual(len(units),4)
        self.assertNotEqual(index[s]["a"],index[t]["c"])
        self.assertEqual(index[s]["b"],index[t]["e"])

    def test_voucher_reciprocity_and_missing(self):
        def row(a,b,n):
            return dict(study="example",sample=n,parts=1,run=n,biosample=n,left_full=a,right_full=b)
        data=[row("A","B","1"),row("B","A","2")]
        def status():
            return [r["status"] for r in links(data,"full")]
        self.assertEqual(status(),["reciprocal"]*2)
        data[0]["parts"]=2
        self.assertEqual(status(),["multi_run"]*2)
        data.append(row("B","A","3"))
        self.assertEqual(status(),["ambiguous"]*3)
        self.assertEqual(collector_keys("Unknown s.n."),("",""))
        self.assertEqual(collector_keys("ao and bo 19")[1],"ao/19")


class AgreementTests(unittest.TestCase):
    def test_filter_independence(self):
        r=dict(local_gate="candidate",retained="")
        s=dict.fromkeys(SOURCES,"absent")
        self.assertEqual(criterion(r,s)["genetic"],0)
        s.update(chen="ab",chen50="ab")
        self.assertEqual(criterion(r,s)["genetic"],1)
        self.assertEqual(criterion(r,s)["both"],0)
        r["retained"]="1"
        self.assertEqual(criterion(r,s)["both"],1)
        s["paired_kew4"]="bc"
        self.assertEqual(criterion(r,s)["genetic"],0)
        self.assertEqual(criterion(r,s)["no_contrary"],0)
        self.assertEqual(criterion(r,s)["published"],1)

    def test_original_sister_is_required(self):
        row=dict(direct="0",decisive="350",vote="ab")
        self.assertEqual(direction(row,"vote"),"changed_sister")
        row.update(direct="1",decisive="0")
        self.assertEqual(direction(row,"vote"),"unseen")
        row.update(decisive="1")
        with self.assertRaises(ValueError):
            direction(row,"vote")
        row.update(vote="")
        self.assertEqual(direction(row,"vote"),"undecided")

    def test_paired_exact_tables(self):
        data=list(rows(FOLDER/"opposed/summary.tsv"))
        self.assertEqual(len(data),78)
        for r in data:
            matrix=[[int(r[x+"_"+y]) for y in ("ab","ac","bc","u")] for x in ("ab","ac","bc","u")]
            self.assertEqual(sum(sum(v) for v in matrix),int(r["opportunities"]))
            self.assertEqual(sum(matrix[i][i] for i in range(3)),int(r["same"]))
            self.assertEqual(sum(matrix[3]),0)
            self.assertEqual(sum(q[3] for q in matrix),int(r["unresolved"]))
            self.assertLessEqual(int(r["lower_bound"]),int(r["different"])+int(r["unresolved"]))
            self.assertEqual(sum(int(r[k]) for k in ("same","different","unresolved")),int(r["opportunities"]))
        original={r["node"] for r in data if r["panel"]=="main" and r["scope"]=="expanded" and r["opposed"]=="1"}
        restricted=[r for r in data if r["panel"]=="main" and r["scope"]=="literal"]
        self.assertEqual(len(original),13)
        self.assertEqual(original,{r["node"] for r in restricted})
        self.assertEqual(Counter((int(r["opportunities"])>0,r["opposed"]) for r in restricted),
                         {(True,"1"):5,(False,"0"):8})


class AtlasTests(unittest.TestCase):
    def test_lookup_never_merges_names(self):
        tree=Index([dict(id="r",sample="",parent=""),dict(id="u",sample="u",parent="r"),
                    dict(id="v",sample="v",parent="r")])
        records={s:dict(record=s,unit=t,scientific_name="Genus dubius",sample=s,accepted_id="",
                        study=s,ref_family=f,ref_order="",issue="")
                 for s,t,f in [("k","u","A"),("z","u","B"),("y","v","A")]}
        labels={u:atlas.label_group(u,[v for v in records.values() if v["unit"]==u]) for u in tree.tips}
        ref=[dict(name="A",zh="甲科")]
        def find(term):
            return atlas.match(term,tree,records,labels,ref,False)
        self.assertEqual(find("Genus dubius"),["u","v"])
        self.assertEqual(find("k"),["u"])
        self.assertEqual(find("甲科"),["v"])
        self.assertEqual(find("r"),["u","v"])
        self.assertEqual(find("unknown"),[])
        with patch.object(atlas,"material_table",return_value=(records,ref)), \
             patch.object(atlas,"mappings",return_value=(labels,{})), \
             patch.object(atlas,"load_tree",return_value=tree):
            result=atlas.query(["Genus dubius","甲科"],"joint",1)
            self.assertEqual((result["mrca"],result["tips"],len(result["examples"])),("r",2,1))
            with self.assertRaisesRegex(ValueError,"无法"):
                atlas.query(["unknown"],"joint",1)

    def test_registrations_before_topology(self):
        from tibo.systematics.stability import inspect_group
        tree=Index(dict(id=k,parent=p,sample=k if k.islower() else "") for k,p in
                   [("R",""),("B","R"),("a","B"),("b","B"),("c","R"),("d","R")])
        parts=dict(a=["a1","a2"],b=["b"],c=["c"],d=["d"])
        def compare_group(*ids):
            return inspect_group(tree,parts,set(ids))
        self.assertEqual(compare_group("a1","b")["status"],"split_unit")
        self.assertEqual(compare_group("a1","a2")["status"],"merged_unit")
        self.assertEqual(compare_group("a1","a2","b")["status"],"exact")
        self.assertEqual(compare_group("c","d")["status"],"unresolved")
        witness=compare_group("b","c")
        self.assertEqual((witness["status"],witness["inside"],witness["other"],witness["remaining"]),
                         ("crossing","b","a","c"))

    def test_id_is_checked_even_when_parent_is_correct(self):
        tree=Index([dict(id="bad",sample="",parent=""),dict(id="u",sample="u",parent="bad"),
                    dict(id="v",sample="v",parent="bad")])
        with self.assertRaisesRegex(ValueError,"content ID"):
            list(atlas.checked_nodes(tree,{u:dict(materials=u) for u in "uv"},True))
