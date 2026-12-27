"""Conditional joint comparisons of all four nuclear trees. No name, rank or time used."""
from collections import Counter,defaultdict
from itertools import combinations
from . import DATA,GEN,ensure,rows
from .common import Union,Profile,mapped,pairwise_constraints,prune
from .compare import signature
from .genetic import match
from .materials import STUDIES
from .placement import screened
from .tree import Index


def unite(keys,ids,exact=False,*,singleton=False):
    """Work in units of publication records, permitting only fully checked cliques."""
    u=Union((s,x) for s in STUDIES for x in keys[s])
    neighbours=defaultdict(set)
    for s,t in combinations(STUDIES,2):
        for x,y in match(keys[s],keys[t],complete=exact).items():
            if singleton and (len(keys[s][x])!=1 or len(keys[t][y])!=1):
                continue
            a,b=(s,x),(t,y)
            neighbours[a].add(b)
            neighbours[b].add(a)
            u.join(a,b)
    mapping={s:{} for s in STUDIES}
    units=[]
    used=set()
    for group in u.components():
        eligible=(len(group)==len({s for s,x in group}) and all(len(neighbours[e])==len(group)-1 for e in group))
        for members in ([group] if eligible else [[r] for r in sorted(group)]):
            items=sorted(members,key=lambda r:STUDIES.index(r[0]))
            labels=[ids[s][x] for s,x in items]
            common=set.intersection(*(keys[s][x] for s,x in items))
            same=all(keys[s][x]==common for s,x in items)
            if len(items)==1:
                basis="inconsistent_component" if not eligible else "unpaired"
            else:
                ensure(common,"matched clique without a globally shared identifier")
                basis="same_set" if same else "overlap"
            key="tbu"+signature(labels)
            ensure(key not in used,"unit ID collision")
            used.add(key)
            for s,x in items:
                mapping[s][x]=key
            units.append(dict(unit=key,basis=basis,members=len(items),materials=",".join(labels),
                              shared=",".join(sorted(common)),**{s:dict(items).get(s,"") for s in STUDIES}))
    return mapping,units


def profile(g,trees,ids,exact=False,screen=True,start=None):
    mapping,units=unite(g.keys,ids,exact)
    normalized={}
    for s in STUDIES:
        raw=(start or g.tree) if s=="kew4" else (screened(s,trees[s]) if screen else trees[s])
        normalized[s]=mapped(raw,mapping[s])
    conflicts=list(pairwise_constraints(normalized))
    conditioned,excluded=prune(normalized,conflicts)
    ensure(start or not excluded.get("kew4"),"Kew projection drift")
    return Profile(conditioned),units,conflicts,excluded
from . import check_file,dump,tsv
from .common import strict
from .compare import Crossings

DIR=DATA/"synthesis"
VERSION="g20261226.6"
MODES={"screen_overlap":(False,True),"screen_exact":(True,True),
       "raw_overlap":(False,False),"raw_exact":(True,False)}


def identifiers():
    ids={s:{} for s in STUDIES}
    for r in rows(GEN/"registry.tsv.gz"):
        if r["study"] in ids:
            ids[r["study"]][r["sample"]]=r["id"]
    ids["kew4"]={r["sample"]:r["id"] for r in rows(DATA/"reference/registry4.tsv.gz")}
    ensure(len(set(x for values in ids.values() for x in values.values()))==sum(map(len,ids.values())),
           "duplicate occurrence ID")
    return ids


def source_trees():
    # Reduce the input fields here to make a label-free reproduction possible.
    return {s:Index({k:r[k] for k in ("id","parent","sample","q1","LPP","lpp_percent","pp1","wastral") if k in r}
             for r in rows((DATA/"kew4" if s=="kew4" else GEN)/(s+".tsv.gz"))) for s in STUDIES}


def displays(p,kw):
    witness=Index(p.build())
    checks=p.verify(witness)
    optional={}
    fixed,examples,details=strict(p,witness,[(set(kw),optional)])
    view=witness.projected_splits(kw)
    for chain in view.values():
        ensure(len({v in optional for v in chain})==1,"inconsistent projected chain")
    needed={grp for grp,chain in view.items() if chain[0] not in optional}
    return witness,fixed,examples,details,checks,view,needed,optional


def conditional(p,kw,expected):
    """Source ablation with the pre-existing holds fixed, including each source's original missingness."""
    peers=STUDIES[1:]
    for size in (1,2):
        for group in combinations(peers,size):
            subset=Profile({s:p.trees[s] for s in ("kew4",*group)})
            witness=Index(subset.build())
            optional={}
            strict(subset,witness,[(set(kw),optional)])
            present=witness.projected_splits(kw)
            forced={g for g in expected if g in present and present[g][0] not in optional}
            yield group,forced


def extended(raw,base,groups):
    """Construct a laminar family with the existing Kew node names wherever possible."""
    all_leaves=frozenset(raw.leaf)
    parents=dict.fromkeys(all_leaves,"")
    original=raw.projected_splits({k:k for k in raw.leaf})
    records=[]
    identifiers=base.identifiers.copy()
    for group in [all_leaves]+sorted(groups,key=lambda x:(-len(x),min(x))):
        code="tbc"+signature(base.sample_ids[x] for x in group)
        k=raw.root if group==all_leaves else (original[group][0] if group in original else "syn-"+code[3:])
        ensure(identifiers.get(k,code)==code,"membership changed")
        identifiers[k]=code
        ancestor={parents[x] for x in group}
        ensure(len(ancestor)==1,"non-laminar result")
        records.append((min(raw.position[x] for x in group),dict(id=k,parent=ancestor.pop(),sample="")))
        for x in group:
            parents[x]=k
    records.extend((i,dict(id=raw.leaf[x],parent=parents[x],sample=x)) for i,x in enumerate(raw.tips))
    tree=Index(r for _,r in sorted(records,key=lambda pair:pair[0]))
    ensure(len(set(identifiers.values()))==len(identifiers),"ID collision")
    ensure(groups==tree.projected_splits({k:k for k in raw.leaf}).keys(),"new unintended resolution")
    return tree,identifiers


class Synthesis:
    """A second hypothesis on the same 20,475 occurrences. G5 remains the working edition."""
    def __init__(self,g,trees,ablation=True):
        raw=trees["kew4"]
        ids=identifiers()
        ensure(ids["kew4"]==g.sample_ids,"Kew registry drift")
        self.release=VERSION
        self.sample_ids=ids["kew4"]
        base=g.tree.projected_splits({k:k for k in raw.leaf})
        original=raw.projected_splits({k:k for k in raw.leaf})
        cases,dependencies={},{}
        self.files={}
        self.summary=dict(scenarios={})
        self.rows=[]
        self.witnesses=[]
        self.paths=[]
        for mode,(exact,screen) in MODES.items():
            p,units,collisions,excluded=profile(g,trees,ids,exact,screen)
            kw={r["unit"]:r["kew4"] for r in units if r["kew4"]}
            ensure(set(kw.values())==raw.leaf.keys(),"incomplete Kew units")
            witness,fixed,examples,details,checks,view,necessary,optional=displays(p,kw)
            ensure(base.keys()<=necessary,"lost a G5 grouping")
            cases[mode]=extra=necessary-base.keys()
            for group,chain in view.items():
                if group in base:
                    continue
                triple=optional.get(chain[0],())
                self.paths.append(dict(mode=mode,id="tbc"+signature(ids["kew4"][s] for s in group),
                    size=len(group),required=int(group in extra),path=",".join(chain),
                    counterexample=",".join(kw[x] for x in triple),members=",".join(sorted(group))))
            self.summary["scenarios"][mode]=dict(units=len(units),membership=dict(Counter(r["basis"] for r in units)),
                shared_by=dict(sorted(Counter(str(r["members"]) for r in units).items())),
                crossings=len(collisions),excluded={s:len(excluded.get(s,())) for s in STUDIES},display=checks,
                total_clades=len(witness.pre)-len(units)-1,projected=len(view),strict_projected=len(necessary),
                added=len(extra),**details)
            self.files[mode+"/units.tsv"]=tsv(units)
            self.files[mode+"/conflicts.tsv"]=tsv(collisions)
            self.files[mode+"/witness.nwk"]=witness.newick()
            self.files[mode+"/strict.nwk"]=fixed.newick()
            self.files[mode+"/optional.tsv"]=tsv(dict(node=k,a=v[0],b=v[1],outside=v[2])
                                                 for k,v in sorted(examples.items()))
            self.files[mode+"/witness.tsv"]=tsv(witness.records[k] for k in witness.pre)
            self.files[mode+"/strict.tsv"]=tsv(fixed.records[k] for k in fixed.pre)
            if mode=="screen_exact" and ablation:
                dependencies=dict(conditional(p,kw,extra))
        added=set.intersection(*cases.values())
        all_cases=set.union(*cases.values())
        self.tree,self.identifiers=extended(raw,g,base.keys()|added)
        self.keep=set(self.tree.pre)
        self.added=self.keep-g.keep
        by_id={v:k for k,v in self.identifiers.items()}
        tester=Crossings(original)
        self.proposals=[]
        base_decisions={r["node"]:r for r in g.decisions}
        for group in sorted(all_cases,key=lambda x:(-len(x),min(x),sorted(x))):
            key="tbc"+signature(ids["kew4"][s] for s in group)
            origin=original[group][0] if group in original else ""
            k=by_id.get(key,"")
            mrca=g.tree.mrca(group)
            opposite=tester.conflicts(group)
            opposed=sorted(v for chain in opposite.values() for v in chain)
            q=[float(raw.records[v]["q1"]) for v in opposed if raw.records[v].get("q1")]
            conditions=[label for label,groups in cases.items() if group in groups]
            minimal=[sources for sources,satisfies in dependencies.items() if group in satisfies and
                     not any(group in result and set(other)<set(sources) for other,result in dependencies.items())]
            record=dict(id=key,node=k if group in added else "",tips=len(group),retained=int(group in added),
                treatments=",".join(conditions),in_g5=mrca,g5_tips=g.tree.n(mrca),source_node=origin,
                source_status=base_decisions[origin]["decision"] if origin else "different_group",
                source_q1=raw.records[origin]["q1"] if origin else "",crossings=len(opposed),
                highest_opposing_q1=max(q) if q else "",opposing=",".join(opposed),
                minimum_sources=",".join("+".join(group) for group in minimal),
                members=",".join(sorted(group)))
            self.proposals.append(record)
            if group not in added:
                continue
            self.rows.append(record)
            for alt,chain in opposite.items():
                for v in chain:
                    self.witnesses.append(dict(node=k,id=key,opposing=v,q1=raw.records[v]["q1"],
                        pp1=raw.records[v].get("pp1",""),wastral=raw.records[v].get("wastral",""),
                        shared=min(group&alt),synthesis_only=min(group-alt),kew_only=min(alt-group)))
        ensure(set(r["node"] for r in self.rows)==self.added and g.keep<=self.keep,"synthesis bookkeeping drift")
        self.summary.update(samples=len(raw.tips),nodes=len(self.keep),internal=len(self.keep)-len(raw.tips),
            polytomies=sum(len(self.tree.children[k])>2 for k in self.tree.pre),
            largest_fan=max(map(len,self.tree.children.values())),union=len(all_cases),added=len(self.added),
            origin=dict(Counter(r["source_status"] for r in self.rows)),
            crossed_majority=sum(float(r["highest_opposing_q1"] or 0)>0.5 for r in self.rows),
            minimal_sources=dict(Counter(r["minimum_sources"] for r in self.rows)))
        additions={r["node"]:r for r in self.rows}
        self.decisions=[]
        for k in self.tree.pre:
            r=additions.get(k)
            self.decisions.append(dict(node=k,id=self.identifiers[k],sample_count=self.tree.n(k),retained=1,
                decision="synthesis" if r else base_decisions[k]["decision"],
                q1=base_decisions[k]["q1"] if k in base_decisions else "",
                original_node=k if k in base_decisions else "",
                compared=",".join(MODES) if r else "",minimal_peers=r["minimum_sources"] if r else ""))
        self.files["candidates.tsv"]=tsv(compact(self.proposals,raw.leaf))
        self.files["treatments.tsv"]=tsv(compact(self.paths,raw.leaf))
        self.files["additions.tsv"]=tsv(self.rows)
        self.files["crossings.tsv"]=tsv(self.witnesses)
        self.files["summary.json"]=dump(dict(release=VERSION,**self.summary))

    def table(self):
        for k in self.tree.pre:
            sample=self.tree.records[k]["sample"]
            yield dict(id=self.identifiers[k],parent=self.identifiers.get(self.tree.parent[k],""),
                       sample=self.sample_ids.get(sample,""),source=k)

    def verify(self):
        ensure(list(rows(DIR/"hierarchy.tsv.gz"))==list(self.table()),"G6 changed")
        for path in ("additions.tsv","summary.json"):
            ensure(self.files[path]==(DIR/path).read_text(),"G6 synthesis differs: "+path)
        return True
def compact(items,universe):
    """Keep every portable field short, including groups covering almost the whole tree."""
    all_samples=set(universe)
    for r in items:
        group=set(r["members"].split(","))
        ensure(group<=all_samples and len(group)==int(r.get("tips",r.get("size"))),"bad membership list")
        other=len(group)>len(all_samples)//2
        listing=",".join(sorted(all_samples-group)) if other else r["members"]
        ensure(len(listing)<131072,"large member field needs a separate normalized table")
        yield {**r,"members":listing,"members_mode":"all_except" if other else "include"}
