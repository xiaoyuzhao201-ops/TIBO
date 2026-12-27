"""A name-blind classification. This module needs only three topologies, public run IDs
and the Kew occurrence registry. Name and rank overlays are strictly downstream.
"""
from collections import defaultdict,Counter
from math import isfinite
from . import DATA,GEN,rows,ensure
from .tree import Index
from .reuse import tokens
from .compare import Crossings, signature

VERSION="g20261226.3"
STUDIES=("kew4","nuclear","chen")
FIXED=DATA/"genetic"/"run_hierarchy.tsv.gz"


def indexed(records,field,extract):
    data={}
    for row in records:
        key=row[field]
        ensure(key and key not in data,"missing or duplicate sample identifier")
        data[key]=extract(row)
    return data


def inputs():
    trees,keys={},{}
    for study in STUDIES:
        folder=DATA/"kew4" if study=="kew4" else GEN
        trees[study]=Index({k:r[k] for k in ("id","parent","sample","q1") if k in r}
                           for r in rows(folder/f"{study}.tsv.gz"))
        keys[study]=indexed(rows(folder/f"{study}_samples.tsv.gz"),"sample",tokens)
    register=indexed(rows(DATA/"reference"/"registry4.tsv.gz"),"sample",lambda r:r["id"])
    return trees,keys,register


def match(left,right,complete=False):
    """Any shared run, rejecting both ends of one-to-many links *before* further tests."""
    index=defaultdict(set)
    for k,ids in right.items():
        for uid in ids:
            index[uid].add(k)
    pairs={k:set().union(*(index[uid] for uid in ids)) for k,ids in left.items() if ids}
    reverse=Counter(x for vs in pairs.values() for x in vs)
    result={}
    for k,vs in pairs.items():
        if len(vs)!=1:
            continue
        v,=vs
        if reverse[v]==1 and (not complete or left[k]==right[v]):
            result[k]=v
    return result


def project(src,dst,links):
    """Return the evidence status of non-trivial clusters only. Chains remain chains."""
    left=src.projected_splits(links)
    right=dst.projected_splits({v:v for v in links.values()})
    index=Crossings(right)
    checked={}
    for group,chain in left.items():
        other=right.get(group,[])
        status="shared" if other else ("conflict" if next(index.matches(group),None) is not None else "compatible")
        for k in chain:
            checked[k]=(status,len(group),other)
    return checked


class Genetic:
    def __init__(self,trees,keys,register,studies=STUDIES,version=VERSION,candidates=None):
        base=trees["kew4"]
        ensure(set(register)==base.leaf.keys() and all(register.values()) and
               len(set(register.values()))==len(register),"occurrence register")
        for r in base.records.values():
            if r.get("q1"):
                ensure(isfinite(float(r["q1"])) and 0<=float(r["q1"])<=1,"invalid quartet proportion")
        self.studies=studies
        for study in studies:
            ensure(trees[study].leaf.keys()==keys[study].keys(),"missing run metadata")
        self.release=version
        self.links={}
        self.complete={}
        self.probes={}
        self.decisions=[]
        self.exact={}
        self.status={}
        self.identifiers={}
        self.sample_ids=register
        if candidates is None:
            candidates=base.screen()
        else:
            ensure(base.root in candidates and set(base.leaf.values())<=candidates<=base.records.keys(),
                   "bad external edge filter")
        excluded=set()
        for study in studies[1:]:
            a,b=keys["kew4"],keys[study]
            self.links[study]=links=match(a,b)
            self.complete[study]={x:y for x,y in links.items() if a[x]==b[y]}
            self.probes[study]=checks=project(base,trees[study],links)
            excluded.update(k for k,(result,_,_) in checks.items() if result=="conflict")
        self.keep=candidates-excluded
        self.tree=t=Index(base.contraction(self.keep))
        ensure(t.tips==base.tips and all(t.bounds[k]==base.bounds[k] for k in t.pre),"novel clade")
        for k in base.pre:
            obs={s:d.get(k,("unassessed",0,[]))[0] for s,d in self.probes.items()}
            if not base.children[k]:
                uid=register[base.records[k]["sample"]]
                decision="sample"
            else:
                uid="tbc"+signature(register[s] for s in base.descendants(k))
                if k==base.root:
                    decision="root"
                elif not base.records[k].get("q1"):
                    decision="unmeasured"
                elif k not in candidates:
                    decision="no_majority"
                elif k in excluded:
                    decision="run_conflict"
                elif "shared" in obs.values():
                    decision="retained_shared"
                else:
                    decision="retained_local"
            self.identifiers[k]=uid
            self.decisions.append(dict(id=uid,node=k,parent=base.parent[k],sample_count=base.n(k),
                decision=decision,retained=int(k in self.keep),q1=base.records[k].get("q1",""),**obs))
        ensure(len(set(self.identifiers.values()))==len(base.pre),"non-unique cluster")
        self.summary=dict(samples=len(t.tips),nodes=len(t.pre),internal=len(t.pre)-len(t.tips),
            polytomies=sum(len(v)>2 for v in t.children.values()),largest_fan=max(map(len,t.children.values())),
            decisions=dict(Counter(r["decision"] for r in self.decisions)),
            any_run={s:len(d) for s,d in self.links.items()},same_run_set={s:len(d) for s,d in self.complete.items()})
        self._audit_sampling(trees)

    def _audit_sampling(self,trees):
        """A reference chronogram may be compared only at an identical set of sampled run sets."""
        for study in self.studies[1:]:
            src,dst=self.tree,trees[study]
            full=self.complete[study]
            exact={}
            status={}
            for k in src.pre:
                if not src.children[k]:
                    continue
                tips=src.descendants(k)
                shared=[full[s] for s in tips if s in full]
                code="no_identical_set"
                if shared:
                    code="partial"
                    if len(shared)==len(tips):
                        peer=dst.mrca(shared)
                        if len(shared)==dst.n(peer):
                            code="same_run_sets"
                            exact[k]=peer
                        else:
                            code="external_samples"
                status[k]=code
            self.status[study]=status
            self.exact[study]=exact
        self.summary["sample_scope"]={s:dict(Counter(d.values())) for s,d in self.status.items()}

    def table(self):
        for k in self.tree.pre:
            yield dict(id=self.identifiers[k],parent=self.identifiers.get(self.tree.parent[k],""),
                       sample=self.sample_ids.get(self.tree.records[k]["sample"],""),source=k)

    def verify(self):
        ensure(list(rows(FIXED))==list(self.table()),"run-only hierarchy differs from frozen table")
        return True
