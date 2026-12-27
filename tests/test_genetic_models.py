"""Independent counts and difficult cases for the sampled trees and the character models."""
import json
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from tibo import ROOT
from tibo.systematics import DATA, rows, GEN
from tibo.systematics.classify import Classification
from tibo.systematics.compare import alismatales, Crossings, opposing
from tibo.systematics.focal import focal_products
from tibo.systematics.output import publish_classification
from tibo.systematics.query import open_index,timeslice
from tibo.systematics.reuse import identity_sensitivity,tokens
from tibo.systematics.tree import Index
from tibo.systematics.guides import coverage
from tibo.fieldwork import Matrix,SOURCES,alternatives,experiments,four_states,influence,spectrum
from tibo.ancestry import sankoff


def independent(children,root,known,ratio,force):
    """Min-plus recurrence carrying a two-variable polynomial before any backtracking."""
    def dp(x):
        parts=[dp(y) for y in children[x]]
        answer={}
        for p in range(2):
            if known.get(x,p)!=p or (x==root and force is not None and force!=p):
                continue
            total=Counter({(0,0):1})
            for part in parts:
                costs=Counter()
                for q,records in part.items():
                    for (a,b),n in records.items():
                        costs[a+(p<q),b+(p>q)]+=n
                def price(t):
                    return t[0]*ratio[0]+t[1]*ratio[1]
                best=min(map(price,costs))
                nxt=Counter()
                for key,count in costs.items():
                    if price(key)==best:
                        for (a,b),n in total.items():
                            nxt[a+key[0],b+key[1]]+=count*n
                total=nxt
            answer[p]=total
        return answer
    costs=sum(dp(root).values(),Counter())
    best=min(g*ratio[0]+l*ratio[1] for g,l in costs)
    return best,{(g,l):n for (g,l),n in costs.items() if g*ratio[0]+l*ratio[1]==best}


class Logic(unittest.TestCase):
    def test_resolution_is_not_conflict(self):
        samples={s:dict(ref_order="Alismatales",ref_family={"a":"Araceae","t":"Tofieldiaceae",
            "c":"Hydrocharitaceae"}[s[0]]) for s in ("a1","a2","t1","c1","c2")}
        def make(groups):
            records=[dict(id="root",sample="",parent="")]
            for g in groups:
                p="root"
                if len(g)>1:
                    p="group"+g[0]
                    records.append(dict(id=p,sample="",parent="root"))
                records.extend(dict(id=s,sample=s,parent=p) for s in g)
            return Index(records)
        tree=make([[s] for s in samples])
        self.assertEqual(alismatales(tree,samples)["resolution"],"unresolved")
        tree=make([["a1","t1"],["a2"],["c1","c2"]])
        self.assertEqual(alismatales(tree,samples)["resolution"],"partition_conflict")
        self.assertEqual(alismatales(tree,samples,{"a1","t1","c1","c2"})["resolution"],"H1")

    def test_run_formats(self):
        for bad in ("","PRJEB19","GCF_001","ERR1_name","_1234","ERS1"):
            self.assertFalse(tokens({"accession":bad}))
        self.assertEqual(tokens({"accession":"ERR1_ERR2_ERR3"}),{"ERR1","ERR2","ERR3"})
        self.assertEqual(tokens({"data_source":"$SRR2"}),{"SRR2"})

    def test_inverted_index(self):
        splits={frozenset("abc"):["aa"],frozenset("ab"):["bb"],frozenset("def"):["cc"]}
        index=Crossings(splits)
        for flags in product([0,1],repeat=6):
            group={k for k,x in zip("abcdef",flags) if x}
            self.assertEqual(list(opposing(group,splits)), list(index.conflicts(frozenset(group)).values()))

    def test_multistate_optima_with_unknowns(self):
        # Brute-force all assignments independently.
        graph={"r":["a","b","c"],"a":["d","e"]}
        known={"b":2,"c":0,"d":1}
        for costs in ([[0,1,1],[1,0,1],[1,1,0]],[[0,1,2],[1,0,1],[2,1,0]]):
            scores=defaultdict(Counter)
            for x,y,z in product(range(3),repeat=3):
                a=dict(known,r=x,a=y,e=z)
                edges=[(a[k],a[j]) for k,kids in graph.items() for j in kids]
                score=sum(costs[u][v] for u,v in edges)
                scores[score][sum(u!=v==2 for u,v in edges),sum(u==2!=v for u,v in edges)]+=1
            fit=sankoff(graph,"r",known,[0,1,2],costs)
            self.assertEqual(fit["cost"],min(scores))
            self.assertEqual({(s["gains"],s["losses"]):s["histories"] for s in spectrum(fit,2)},scores[min(scores)])


class ClassificationModels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=Classification("kew4")
        cls.ms={}
        for study,file in SOURCES.items():
            tree=cls.c.trees[study]
            records=list(rows(DATA/"habitat"/(file+".tsv")))
            cls.ms[study]=Matrix(tree,cls.c.samples[study],tree.mrca([r["sample"] for r in records]),records)

    def test_support_disagreement(self):
        from tibo.systematics.support import methods
        outputs=dict(methods(self.c))
        self.assertEqual(json.loads(outputs["method-counts.json"]),dict(both=18597,one_missing=1875,
            both_missing=1,weighted_high=48,other_high=0,missing_weighted_retained=1209))
        entries=outputs["method-discordance.tsv"].splitlines()[1:]
        self.assertEqual(len(entries),48)
        self.assertTrue(all("no_majority" in row for row in entries))

    def test_lifeform_experiment(self):
        from tibo.lifeform import scenarios
        ms={"matrix."+k:v for k,v in self.ms.items()}
        original=json.dumps({k:v.records for k,v in self.ms.items()})
        probes=list(scenarios(ms,self.c))
        self.assertEqual([v.infer(root=["other"])["unknown"] for _,_,v in probes],[106,86,82,205,164,152])
        for study,_,m in probes:
            self.assertEqual(m.infer(root=["other"])["spectrum"],self.ms[study].infer(root=["other"])["spectrum"])
        self.assertEqual(original,json.dumps({k:v.records for k,v in self.ms.items()}))
        extras=list(rows(DATA/"ecology-extra"/"wcvp.tsv"))
        self.assertEqual(len(extras),77)
        for change in (dict(wcvp_id="wrong"),dict(marine="1"),dict(material_direct="1"),dict(accession="bad")):
            with self.assertRaises(ValueError):
                list(scenarios(ms,self.c,[dict(extras[0],**change),*extras[1:]]))

    def test_material_link_check(self):
        for study,mode in (("nuclear","shared_run"),("chen","author_sample")):
            records=[dict(r) for r in self.ms[study].records.values()]
            next(r for r in records if r["match"]==mode)[mode if study=="nuclear" else "chen_sample"]="bad"
            with self.assertRaises(ValueError):
                Matrix(self.c.trees[study],self.c.samples[study],self.ms[study].root,records)

    def test_counts(self):
        c=self.c
        self.assertTrue(c.verified_hierarchy())
        self.assertEqual(len(c.tibo.pre),32104)
        self.assertEqual([c.triples[s]["resolution"] for s in ("kew4","nuclear","plastid","chen","tibo")],
                         ["H1","H0","H2","H0","unresolved"])
        self.assertEqual(len(c.majority),12333+20475+1)
        self.assertEqual((len(c.blocked&c.majority),len((c.blocked-c.alternative_veto["strict"])&c.majority)),(705,27))
        self.assertEqual(c.summary["tibo"]["decisions"]["unmeasured"],1)
        self.assertEqual(c.summary["kew4"]["flagged"],442)
        self.assertEqual(coverage(c)[1]["any_source"],dict(species=20742,genera=11911,outside=0))

    def test_topology_does_not_use_ranks(self):
        # Remove all labels and WCVP-to-APG annotations after name linking. Nothing affecting
        # the chosen edges, terminal population or their parentage must change.
        c=self.c
        source=c.trees["kew4"]
        held={k for k,v in c.branch_tests.items() if "conflict" in v.values()}
        trimmed=Index(dict(id=r["id"],parent=r["parent"],sample=r["sample"])
                      for r in source.contraction(source.screen()-held))
        self.assertEqual(trimmed.parent,c.tibo.parent)
        self.assertEqual(trimmed.tips,source.tips)

    def test_sensitivity(self):
        dropped,stats,kept=identity_sensitivity(self.c)
        self.assertEqual(len(dropped),13)
        self.assertEqual(stats["restored"],["k4-n06714","k4-n07090","k4-n07112"])
        self.assertEqual(stats["internal"],11631)
        self.assertFalse(stats["newly_excluded"])
        self.assertTrue(kept<=self.c.majority)

    def test_focal(self):
        result=json.loads(dict(focal_products(self.c))["focus/summary.json"])
        self.assertEqual(result["three"]["counts"],dict(A=7,T=1,C=19))
        self.assertEqual(result["three"]["common"],22)
        self.assertEqual(result["three"]["full"],"H1 / H0 / H2")
        self.assertEqual(result["runs"]["leave_one_out"],{"H1 / H0 / H0":52})

    def test_alternative_topologies(self):
        by=defaultdict(dict)
        for r in alternatives(self.ms,self.c):
            key=r["matrix"],r["scope"],r["field"],r["gain"],r["loss"]
            by[key][r["topology"]]=r["cost"],r["gains_losses_count"]
        self.assertEqual(len(by),108)
        for x in by.values():
            self.assertEqual(len(x),4)
            self.assertEqual(len(set(x.values())),1)

    def test_optimal_cost_count_and_spectrum(self):
        # Separate algorithm, all 324 cases. The headline ranges cannot be hardcoded.
        for record in experiments(self.ms):
            m=self.ms[record["matrix"]]
            obs=m.coding(record["field"],record["scope"],[0,1])
            forced=None if record["root"]=="free" else record["root"]
            cost,counts=independent(m.children,m.root,obs,(record["gain"],record["loss"]),forced)
            joint=" ".join(f"{g}/{l}x{v}" for (g,l),v in sorted(counts.items()))
            self.assertEqual((record["minimum_cost"],record["optima"],record["gains_losses_count"]),
                             (cost,sum(counts.values()),joint))

    def test_masked_and_multistate(self):
        outcome=list(influence(self.ms))
        self.assertEqual(len(outcome),259)
        self.assertEqual({r["sample"] for r in outcome if r["matrix"]=="kew4" and r["gains_max"]<4},{"k4-s00046"})
        four=four_states(self.ms["chen"])
        self.assertEqual({s["gains"] for s in four["free.all.equal"]["spectrum"]},{2})
        self.assertEqual({s["gains"] for s in four["free.all.ordered"]["spectrum"]},{2,3})

    def test_name_blind_classification(self):
        from tibo.systematics.robustness import screens
        core=self.c.core
        self.assertTrue(core.verify())
        self.assertEqual(len(core.tree.pre),32527)
        self.assertEqual(core.summary["decisions"],dict(sample=20475,root=1,retained_shared=5501,
                         retained_local=6550,identifier_conflict=282,no_majority=8139,unmeasured=1))
        self.assertEqual(core.summary["any_identifier"],dict(nuclear=8066,chen=55,onekp=59))
        self.assertEqual(len({r["sample"] for r in core.pairs}),8126)
        self.assertEqual(len(core.crossings),1852)
        self.assertEqual(len(self.c.genetic.keep-core.keep),6)
        self.assertEqual(len(core.keep-self.c.genetic.keep),0)
        reports,items,summary=screens(self.c)
        self.assertEqual((len(reports),len(items)),(64,20473))
        self.assertEqual(summary["retained_scope"],dict(unassessed=6550,collapsed_chain=2029,unique_projection=3472))
        self.assertEqual((summary["strong_unique"],summary["same_descendant_sets"]),(2267,1059))

    def test_registered_and_balanced(self):
        from tibo.systematics.balanced import VERSION
        g,a,b=self.c.ena,self.c.synthesis,self.c.balanced
        self.assertTrue(g.verify() and a.verify() and b.verify())
        self.assertEqual(g.summary["any_identifier"],dict(nuclear=8118,chen=55,onekp=383))
        self.assertEqual(g.summary["distinct_kew"],8162)
        self.assertEqual(len(g.keep),32526)
        self.assertEqual(self.c.core.keep-g.keep,{"k4-n08958"})
        self.assertEqual((len(a.added),len(b.added)),(96,78))
        self.assertTrue(g.keep<b.keep<a.keep)
        self.assertEqual(a.summary["crossed_majority"],18)
        self.assertEqual(b.summary["crossed_majority"],0)
        self.assertEqual(b.release,VERSION)
        for tree in (a,b):
            self.assertEqual(set(tree.tree.tips),set(g.tree.tips))
            self.assertEqual(tree.tree.n("syn-4540f3f241106a58f123"),295)
        self.assertIn("syn-95a9aab559872f7e2dc3",a.keep-b.keep)
        self.assertEqual(set(b.keep)-g.keep,{r["node"] for r in b.rows})

    def test_index(self):
        with TemporaryDirectory() as folder:
            publish_classification(Path(folder),self.c)
            with open_index(folder) as q:
                with self.assertRaises(ValueError):
                    q.search("-")
                self.assertEqual(q.search("tbm014968")["sampled"][0]["match_via"],["id"])
                self.assertEqual(q.primary,"inferred")
                self.assertEqual(q.version(q.primary),"g20261226.10")
                self.assertEqual(q.version("locus"),"g20261226.9")
                from tibo.systematics.extent_query import universe,extent,position
                self.assertEqual(q.info["extent"]["focal_coverage"]["groups"],5783)
                self.assertEqual(universe(q,["root"],limit=1)["node"]["units"],22729)
                alis=universe(q,["tbg9001cf3c9c7a34b7321b"])
                self.assertEqual(alis["node"]["units"],388)
                self.assertEqual({r["study"]:r["with_source"] for r in alis["source_projections"]},
                                 dict(kew4=301,chen=91,nuclear=178,onekp=6))
                self.assertEqual(next(r["status"] for r in alis["source_projections"] if r["study"]=="chen"),
                                 "whole_source")
                self.assertTrue(all(r["support"]["q1"]<.5 for r in
                     universe(q,["tbg0db0bcac2092c3d207df"])["original_crossings"]))
                self.assertEqual(len(q.search("tbuf8473715781a38cf67ec")["sampled"]),4)
                pair=universe(q,["s30943","c22-limn2cly19018"])["node"]
                self.assertEqual((pair["units"],pair["occurrences"]),(1,2))
                self.assertEqual(universe(q,["s18517","k4-s00001"],limit=2)["node"]["occurrences"],30770)
                group=extent(q,"泽泻目",limit=2)
                self.assertEqual((group["node"]["tips"],group["must_n"],group["may_n"]),(301,275,275))
                root=extent(q,"k4-n00001",status="may_only")
                self.assertEqual({r["record"] for r in root["records"]},{"tbm005823","tbm014252","tbm014773"})
                self.assertTrue(position(q,"s18517")["outside_reference_possible"])
                self.assertEqual(position(q,"tbm000001")["deepest_must"],"tbm021499")
                with self.assertRaises(ValueError):
                    position(q,"k4-s00001")
                with self.assertRaises(ValueError):
                    universe(q,["s30943"],offset=-1)
                with self.assertRaises(ValueError):
                    extent(q,"k4-n00001",mode="invalid")
                self.assertEqual(q.resolve("k4-n08958","core"),"k4-n08958")
                with self.assertRaises(ValueError):
                    q.resolve("k4-n08958")
                changed,=q.search("k4-n08958")["decisions"]
                self.assertEqual(changed["ena"]["decision"],"identifier_conflict")
                self.assertEqual(changed["core"]["retained"],1)
                self.assertEqual(changed["crossings"][0]["kew_only"],"sample:ERS1829193")
                for code in ("KAYP","ERR2040131","ERS1829193","SAMEA104170175","onekp:KAYP",
                             "sample:ERS1829193","run:ERR2040131","biosample:SAMEA104170175"):
                    archive=q.search(code)
                    self.assertEqual({r["sample"] for r in archive["sampled"] if "archive" in r["match_via"]},
                                     {"k4-s04481","s17607","1kp-KAYP"})
                    self.assertEqual(archive["archive"][0]["onekp"],"KAYP")
                self.assertFalse(q.search("run:KAYP")["archive"])
                synthetic="syn-4540f3f241106a58f123"
                for code in ("synthesis","balanced"):
                    n=q.inspect(synthetic,code)["node"]
                    self.assertIsNone(n["source_record"])
                    self.assertEqual(n["synthesis_proposal"]["tips"],295)
                    self.assertEqual(n["opposing_source"][0]["opposing"],"k4-n00233")
                    self.assertEqual(q.inspect("泽泻目",code)["total_children"],2)
                n=q.search("syn-95a9aab559872f7e2dc3")["synthesis_proposals"][0]
                self.assertEqual(n["simultaneous_review"]["retained"],0)
                from tibo.systematics.interrogate import triplet
                joined=triplet(q,Path(folder),["k4-s03019","k4-s03034","k4-s03036"],"screen_exact")
                self.assertIsNone(joined["required_in_selected"])
                self.assertEqual(joined["scenarios"]["prior_screen_exact"]["required"],"ac|b")
                self.assertEqual(set(joined["scenarios"]["simultaneous_screen_exact"]["possible"]),
                                 {"ab|c","ac|b","bc|a","fan"})
                for term in ("ERR16916968","run:ERR16916968","run:ERR4179984"):
                    result=q.search(term)["sampled"]
                    self.assertTrue(any(r["sample"]=="k4-s00002" and "run" in r["match_via"] for r in result))
                self.assertFalse(q.search("run:ERR1691696")["sampled"])
                self.assertFalse(q.search("assembly:ERR16916968")["sampled"])
                self.assertTrue(q.search("onekp:TVSH")["sampled"])
                from tibo.systematics.placement import locate
                self.assertEqual(locate(q,"s17607")["status"],"archive_link")
                self.assertEqual(locate(q,"s17607",edition="core")["status"],"conditional_range")
                peer,=locate(q,"s30943",edition="locus")["peer_comparisons"]
                self.assertEqual((peer["left_cells"],peer["right_cells"],peer["overlap"]),(3,5,1))
                self.assertEqual((peer["status"],peer["anchored_conflict"],peer["unflagged_conflict"]),
                                 ("anchor_conflict",34,20))
                peer,=locate(q,"c22-limn2cly19018","screened",edition="locus")["peer_comparisons"]
                self.assertEqual((peer["anchored_conflict"],peer["unflagged_conflict"]),(32,19))
                self.assertTrue(peer["examples"])
                self.assertEqual(locate(q,"tbm004480",edition="locus")["region"]["unique_cell"],"fork:k4-n06714")
                self.assertEqual(locate(q,"s13959","screened",edition="locus")["region"]["unique_cell"],"")
                self.assertEqual(locate(q,"k4-s00001")["status"],"original")
                self.assertEqual(locate(q,"s30937")["status"],"direct_link")
                self.assertEqual(locate(q,"s30943",limit=2,edition="locus")["next_offset"],2)
                self.assertEqual(len(locate(q,"tbm009094",offset=2,edition="locus")["positions"]),1)
                self.assertTrue(q.search("k4-n00004")["decisions"][0]["influence"])
                self.assertEqual(len(q.inspect("泽泻目")["node"]["unpaired_ranges"]),9)
                self.assertTrue(all(s["ambiguous_query"] for s in q.search("Zostera angustifolia")["sampled"]))
                self.assertEqual(q.resolve("大叶藻"),q.resolve("Zostera marina"))
                self.assertEqual(q.resolve("鳗草"),q.resolve("tbm014968"))
                self.assertEqual(len(q.search("Potamogeton acutifolius")["uses"]),3)
                self.assertEqual(len(q.search("Zostera angustifolia")["uses"]),2)
                with self.assertRaises(ValueError):
                    q.resolve("Zostera angustifolia")
                self.assertEqual(q.inspect("泽泻目")["total_children"],3)
                self.assertEqual(q.inspect("泽泻目",limit=1)["next_offset"],1)
                self.assertEqual(q.compare(["大叶藻","小丝粉草"],"locus")["mrca"]["node"],"k4-n00089")
                self.assertEqual(q.compare(["大叶藻","小丝粉草"])["mrca"]["node"],"i10-n00092")
                self.assertEqual(q.resolve("k4-n00063"),"i10-n00065")
                self.assertEqual(q.inspect("泽泻目","candidate")["total_children"],2)
                self.assertEqual(locate(q,"tbm004480")["region"]["unique_cell"],"fork:i10-n06490")
                self.assertEqual(q.search("i10-n38528")["fitted_decisions"][0]["decision"],"no_majority")
                with self.assertRaises(ValueError):
                    q.resolve("k4-n00233")
                self.assertEqual(q.resolve("k4-n00233","kew4"),"k4-n00233")
                self.assertFalse(q.search("no such taxon")["sampled"])
                self.assertEqual(q.select("select count(*) as n from species")[0]["n"],350615)
                self.assertEqual(q.select("select count(*) as n from material")[0]["n"],35387)
                self.assertFalse(q.inspect("大叶藻")["node"]["age154"])

    def test_age_cut(self):
        for age,m,count in ((0,154,9511),(100,154,371),(100,247,977),(154,154,1),(200,154,0),(247,247,1)):
            self.assertEqual(timeslice(age,m)["count"],count)
        self.assertEqual(timeslice(100,154,"s01033")["count"],1)
        for k in (-1,float("nan")):
            with self.assertRaises(ValueError):
                timeslice(k,154)
        with self.assertRaises(ValueError):
            timeslice(0,247,"s24257")
