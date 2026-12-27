"""Sensitivity of the projected consensus to prior removal of Kew crossings.

G6 asks what follows given the working G5 tree. In the four additional
treatments Kew enters with all majority edges and participates in the
simultaneous two-sided holds. G7 contains the intersection across all eight.
"""
from collections import Counter
from . import DATA,ensure,rows,tsv,dump
from .compare import signature
from .tree import Index
from .synthesis import compact,MODES,STUDIES,profile,identifiers,displays

DIR=DATA/"balanced"
VERSION="g20261226.7"


class Balanced:
    def __init__(self,g,trees,prior):
        self.release=VERSION
        raw=trees["kew4"]
        initial=Index(raw.contraction(raw.screen()))
        ids=identifiers()
        identity={k:k for k in raw.leaf}
        before=g.tree.projected_splits(identity)
        first=prior.tree.projected_splits(identity)
        all_raw=raw.projected_splits(identity)
        stats={}
        cases={}
        outcomes={}
        self.files={}
        paths=[]
        for mode,(exact,screen) in MODES.items():
            p,units,collisions,excluded=profile(g,trees,ids,exact,screen,start=initial)
            ensure(tsv(units)==prior.files[mode+"/units.tsv"],"changed universe")
            kw={r["unit"]:r["kew4"] for r in units if r["kew4"]}
            witness,kernel,examples,details,checks,view,required,optional=displays(p,kw)
            ensure(before.keys()<=required,"lost a G5 group in a simultaneous hold")
            stats[mode]=dict(units=len(units),crossings=len(collisions),
                excluded={s:len(excluded.get(s,())) for s in STUDIES},display=checks,projected=len(view),
                strict_projected=len(required),extra_to_g5=len(required)-len(before),
                retained_from_g6=len((first.keys()-before.keys())&required),**details)
            cases[mode]=required
            outcomes[mode]={}
            for group in first.keys()-before.keys():
                outcomes[mode][group]="required" if group in required else (
                    "optional" if group in view else "absent_in_witness")
            for group,chain in view.items():
                if group in before:
                    continue
                paths.append(dict(mode=mode,id="tbc"+signature(g.sample_ids[s] for s in group),size=len(group),
                    required=int(group in required),path=",".join(chain),
                    counterexample=",".join(kw[x] for x in optional.get(chain[0],())),members=",".join(sorted(group))))
            self.files[mode+"/conflicts.tsv"]=tsv(collisions)
            self.files[mode+"/witness.tsv"]=tsv(witness.records[k] for k in witness.pre)
            self.files[mode+"/witness.nwk"]=witness.newick()
            self.files[mode+"/strict.nwk"]=kernel.newick()
            self.files[mode+"/optional.tsv"]=tsv(dict(node=k,a=v[0],b=v[1],outside=v[2])
                                                for k,v in sorted(examples.items()))
        second=set.intersection(*cases.values())
        required=first.keys()&second
        self.keep={v for group in required for v in first[group]}|{prior.tree.root}|set(prior.tree.leaf.values())
        self.added=self.keep-g.keep
        self.tree=Index(prior.tree.contraction(self.keep))
        self.identifiers=prior.identifiers
        self.sample_ids=g.sample_ids
        ensure(self.tree.projected_splits(identity).keys()==required,"incorrect consensus")
        changes=[]
        self.rows=[]
        for r in prior.rows:
            group=frozenset(r["members"].split(","))
            status={mode:m[group] for mode,m in outcomes.items()}
            retained=int(group in required)
            changes.append(dict(node=r["node"],id=r["id"],tips=len(group),retained=retained,
                                max_opposing_q1=r["highest_opposing_q1"],**status))
            if retained:
                self.rows.append({**r,"treatments":",".join("prior_"+k for k in MODES)+","+
                                  ",".join("simultaneous_"+k for k in MODES)})
        self.witnesses=[r for r in prior.witnesses if r["node"] in self.keep]
        self.decisions=[]
        for r in prior.decisions:
            if r["node"] not in self.keep:
                continue
            item=dict(r)
            if r["node"] in self.added:
                item.update(decision="eight_profiles",compared="4 prior G5 and 4 simultaneous")
            self.decisions.append(item)
        self.exclusive=[]
        for group in sorted(second-first.keys(),key=lambda x:(-len(x),sorted(x))):
            key="tbc"+signature(g.sample_ids[s] for s in group)
            source=all_raw.get(group,[""])[0]
            self.exclusive.append(dict(id=key,tips=len(group),source_node=source,
                original_q1=raw.records[source].get("q1","") if source else "",
                g5_container=g.tree.mrca(group),members=",".join(sorted(group))))
        self.summary=dict(samples=len(raw.tips),nodes=len(self.keep),internal=len(self.keep)-len(raw.tips),
            polytomies=sum(len(self.tree.children[k])>2 for k in self.tree.pre),
            largest_fan=max(map(len,self.tree.children.values())),added=len(self.added),
            original_majority=len(initial.pre)-len(initial.tips)-1,
            simultaneous_common=len(second),prior_only=len(prior.keep-self.keep),simultaneous_only=len(self.exclusive),
            origin=dict(Counter(r["source_status"] for r in self.rows)),
            crossed_majority=sum(float(r["highest_opposing_q1"] or 0)>0.5 for r in self.rows),scenarios=stats)
        self.files.update({"summary.json":dump(dict(release=VERSION,**self.summary)),
            "additions.tsv":tsv(self.rows),"review.tsv":tsv(changes),"crossings.tsv":tsv(self.witnesses),
            "simultaneous-only.tsv":tsv(compact(self.exclusive,raw.leaf)),"treatments.tsv":tsv(compact(paths,raw.leaf))})

    def table(self):
        for k in self.tree.pre:
            yield dict(id=self.identifiers[k],parent=self.identifiers.get(self.tree.parent[k],""),
                       sample=self.sample_ids.get(self.tree.records[k]["sample"],""),source=k)

    def verify(self):
        ensure(list(rows(DIR/"hierarchy.tsv.gz"))==list(self.table()),"G7 changed")
        for path in ("additions.tsv","review.tsv","summary.json"):
            ensure(self.files[path]==(DIR/path).read_text(),"G7 comparison drift: "+path)
        return True
