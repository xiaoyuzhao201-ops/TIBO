"""G54. Merge all effects of the same withheld G10 unit, including distinct studies."""
import argparse
import gzip
from collections import defaultdict,Counter
from itertools import groupby
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design,SOURCES,LAYERS
from .boundary_logic import requirements
from .boundary_scores import SCORES as BASE,flags,read_profiles
from .early_decisions import source
from .reference_envelope import HOME,VERSION
from .reference_paths import KEYS,ROLES
from .systematics import ensure,rows,tsv,dump

SCORES=HOME/"scores"


def positions(d):
    return ["",*sorted(d.anchor)]


def code(q,values):
    return flags(q,values[1],values[3],values[5])


def profiles(d):
    initial={}
    support=defaultdict(lambda:[0]*4)
    for n,p,q,u,m,tip,*v in read_profiles():
        value=code(q,v)
        k=p,n,u,q
        ensure(k not in initial,"duplicate G40 profile")
        initial[k]=tuple(v)
        if value:
            a=support[n,d.block[u]]
            for j in range(4): a[j]+=bool(value&(1<<j))
    return initial,support


def value(v):
    return sum(1<<i for i,x in enumerate(v) if x)


def revise(current,delta):
    after=[x+y for x,y in zip(current,delta,strict=True)]
    ensure(min(after)>=0,"negative vote support")
    a,b=value(current),value(after)
    ensure(a&3==(a&3)&(a>>2) and b&3==(b&3)&(b>>2),"changed direction encoding")
    return a,b


def reason(before,after):
    if not after[0]:return "none"
    if after[0]==1:return "single"
    if not after[2] or not after[4]:return "half_absent"
    if min(after[2],after[4])==1:return "half_single"
    if before[1::2]!=after[1::2]:return "vote"
    return "coverage"


def category(d,n,anchor,q):
    tree=d.tree
    pos=tree.position[d.anchor[anchor]]
    def inside(node):
        a,b=tree.bounds[node]
        return a<=pos<=b
    if inside(n):
        return "A" if q=="O" else ("L" if inside(tree.children[n][0]) else "R")
    return "C" if inside(tree.parent[n]) else "D"


def changes(d,items):
    initial,support=profiles(d)
    matrix=requirements(source(BASE,"blocks.tsv.gz"))
    for m in matrix.values():
        for k,v in m.items():
            ensure(value(support[k])==value(v),"different original block")
    touched=Counter()
    movements=Counter()
    result=[]
    last=()
    for anchor,group in groupby(items,key=lambda r:r["anchor"]):
        ensure(anchor in d.anchor,"unknown reference")
        delta=defaultdict(lambda:[0]*4)
        for r in group:
            n,p,u,q=r["node"],r["panel"],r["unit"],r["question"]
            key=(anchor,p,n,u,q)
            ensure(last<key and list(r)==KEYS and SOURCES[p][0] in d.samples[anchor],"unregistered changed question")
            last=key
            role=category(d,n,anchor,q)
            ensure(role in ROLES[q],"unknown removal zone")
            new=tuple(int(r[k]) if k in ("n","n0","n1") else r[k] for k in KEYS[5:])
            old=initial[p,n,u,q]
            ensure(new!=old and new[2]+new[4]==new[0] and all(0<=x<=y for x,y in zip(new[::2],old[::2],strict=True)),"wrong coverage")
            for j in (0,2,4):
                ensure(new[j+1] in (("missing",) if not new[j] else ("single",) if new[j]==1 else ("A","B","C","mixed")),"invalid grade")
            a,b=code(q,old),code(q,new)
            touched[anchor,p]+=1
            movements[p,q,role,reason(old,new),a,b]+=1
            if a!=b:
                v=delta[n,d.block[u]]
                for j in range(4):
                    v[j]+=int(bool(b&(1<<j)))-int(bool(a&(1<<j)))
        for layer in LAYERS:
            for k in sorted(delta):
                if k not in matrix[layer]:continue
                a,b=revise(support[k],delta[k])
                if a!=b:
                    result.append(dict(anchor=anchor,layer=layer,node=k[0],block=k[1],before=a,after=b))
    anchors=[]
    for a in positions(d)[1:]:
        present=[p for p,(s,limit) in SOURCES.items() if s in d.samples[a]]
        anchors.append(dict(anchor=a,kew=d.anchor[a],panels=",".join(present),**{p:touched[a,p] for p in SOURCES}))
    table=[dict(panel=p,question=q,role=z,classification=k,before=a,after=b,count=c)
           for (p,q,z,k,a,b),c in sorted(movements.items())]
    return result,anchors,table


def assemble(folder):
    data={}
    for key in ("changes.tsv.gz","summary.tsv","checked.tsv"):
        path=source(folder,key)
        data[key]=(gzip.decompress(path.read_bytes()) if key.endswith(".gz") else path.read_bytes()).decode()
    entries,anchors,table=changes(Design(),rows(folder/"changes.tsv.gz"))
    summary=Counter()
    for row in rows(folder/"summary.tsv"):
        for k in ("pairs","certified","entire_role","path","exact","changed","different_n","different_decision"):
            summary[k]+=int(row[k])
    ensure(sum(r["count"] for r in table)==summary["changed"],"missing changed profile")
    summary.update(dict(all_anchors=len(anchors),registered=sum(bool(r["panels"]) for r in anchors),
                         changed_anchors=sum(bool(sum(r[k] for k in SOURCES)) for r in anchors),
                         blocks=len(entries)))
    return {**data,"anchors":anchors,"movements":table,"blocks":entries,"summary.json":dump({"version":VERSION,**summary})}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paths",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    ensure(a.paths or not a.out,"new study needs regraded cells")
    print(deliver(a.out or SCORES,assemble(a.paths or SCORES),a.out is None))
