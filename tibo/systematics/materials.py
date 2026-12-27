"""Primary classification on directly shared identifiers from four published nuclear trees.

Only equality within the same namespace is allowed. No BioProject, voucher text, synonym,
author label, inferred version mapping or external classification goes into a split test.
"""
from collections import Counter
import re
from . import DATA,GEN,ensure,rows
from .tree import Index
from .reuse import tokens
from .genetic import Genetic,indexed
from .compare import Crossings

VERSION="g20261226.4"
STUDIES=("kew4","nuclear","chen","onekp")
FIXED=GEN/"material_hierarchy.tsv.gz"


def identities(study,r):
    if study=="onekp":
        k=r["sample"]
        return {"onekp:"+k[4:]} if re.fullmatch("1kp-[A-Z]{4}",k) else set()
    x=r.get("accession","")
    if r.get("source","").casefold()=="onekp" and re.fullmatch("[A-Z]{4}",x):
        return {"onekp:"+x}
    if re.fullmatch(r"GC[AF]_[0-9]{9}\.[1-9][0-9]*",x):
        return {"assembly:"+x}
    return {"run:"+v for v in tokens(r)}


def inputs(replacement=None):
    trees,keys={},{}
    for study in STUDIES:
        folder=DATA/"kew4" if study=="kew4" else GEN
        if study=="kew4" and replacement is not None:
            trees[study]=replacement
        else:
            trees[study]=Index({k:r[k] for k in ("id","parent","sample","q1") if k in r}
                               for r in rows(folder/f"{study}.tsv.gz"))
        keys[study]=indexed(rows(folder/f"{study}_samples.tsv.gz"),"sample",lambda r:identities(study,r))
    register=indexed(rows(DATA/"reference"/"registry4.tsv.gz"),"sample",lambda r:r["id"])
    return trees,keys,register


class Materials(Genetic):
    def __init__(self,trees,keys,register,version=VERSION,candidates=None):
        super().__init__(trees,keys,register,STUDIES,version,candidates)
        self.summary["any_identifier"]=self.summary.pop("any_run")
        self.summary["same_identifier_set"]=self.summary.pop("same_run_set")
        self.summary["key_types"]={}
        self.pairs=[]
        self.crossings=[]
        self.projections=[]
        for r in self.decisions:
            if r["decision"]=="run_conflict":
                r["decision"]="identifier_conflict"
        self.summary["decisions"]=dict(Counter(r["decision"] for r in self.decisions))
        for study,pairs in self.links.items():
            kinds=Counter()
            for k,v in sorted(pairs.items()):
                common=keys["kew4"][k]&keys[study][v]
                kind,={entry.split(":")[0] for entry in common}
                kinds[kind]+=1
                self.pairs.append(dict(study=study,sample=k,peer=v,kind=kind,
                    identifiers=",".join(sorted(common)),same_set=int(k in self.complete[study])))
            self.summary["key_types"][study]=dict(kinds)
            self._witnesses(trees,study,pairs,keys)
        for s in self.status:
            for k,a in self.status[s].items():
                if a=="same_run_sets":
                    self.status[s][k]="same_identifier_sets"
        self.summary["sample_scope"]={s:dict(Counter(d.values())) for s,d in self.status.items()}
        self.reused=[]
        usage=Counter(v for row in keys["kew4"].values() for v in row)
        for s,ids in keys["kew4"].items():
            for v in sorted(ids):
                if usage[v]>1:
                    self.reused.append(dict(sample=s,id=register[s],identifier=v,occurrences=usage[v]))

    def _witnesses(self,trees,study,pairs,keys):
        base=trees["kew4"]
        left=base.projected_splits(pairs)
        right=trees[study].projected_splits({v:v for v in pairs.values()})
        index=Crossings(right)
        inverse={v:k for k,v in pairs.items()}
        def one(k):
            return ",".join(sorted(keys[study][k]&keys["kew4"][inverse[k]]))
        for cluster,source in left.items():
            equal=right.get(cluster,[])
            others=index.conflicts(cluster)
            status="conflict" if others else ("shared" if equal else "compatible")
            for k in source:
                ensure(self.probes[study][k]==(status,len(cluster),equal),"inconsistent paired projection")
                self.projections.append(dict(node=k,peer=study,state=status,matched=len(cluster),
                    source_count=base.n(k),source_path=len(source),peer_path=len(equal),equal=",".join(equal),
                    crossings=len(others)))
                if not others:
                    continue
                other=next(iter(others))
                self.crossings.append(dict(node=k,peer=study,q1=base.records[k]["q1"],opposing=",".join(others[other]),
                    matched=len(cluster),shared=one(min(cluster&other)),kew_only=one(min(cluster-other)),
                    peer_only=one(min(other-cluster))))

    def verify(self):
        ensure(list(rows(FIXED))==list(self.table()),"material hierarchy differs from frozen table")
        return True
