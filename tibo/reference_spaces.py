"""G57. Propagate simultaneous reference withdrawals to the G29 projection."""
import argparse
from collections import defaultdict,Counter
from hashlib import sha256
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design,FOCUS,LAYERS,STUDY
from .boundary_logic import Framework,requirements
from .boundary_scores import SCORES as G40
from .early_decisions import source
from .histories import slices
from .marker_logic import simultaneous,partition
from .placement_input import conditioned,products
from .placement_dp import bits
from .reference_results import RESULTS as G54,conditions,apply,cohorts,positions
from .registry import hierarchy
from .systematics import ensure,rows,dump
from .systematics.tree import Index

HOME=STUDY/"g57"
VERSION="g20261227.57"
INPUT=HOME/"positions"


def subtrees(tree):
    return {frozenset(tree.descendants(k)) for k in tree.pre if k!=tree.root and tree.children[k]}


def localize(frame,space):
    """Confirm the entire descendant graph has no cross-boundary variable edge."""
    inside=set(space.parent)-{FOCUS}
    indices={i for k in inside for i in frame.indices[k]}
    scope=frame.nodes[FOCUS].low
    for n in inside:
        ensure(frame.nodes[n].high<=scope,"enlarged descendant")
    for i,group in enumerate(frame.closure.edges):
        for j in group:
            ensure((i in indices)==(j in indices),"nonlocal implication")
        if i in indices:
            ensure(frame.closure.mutex.get(i,set())<=indices,"external exclusion")
    ensure(not frame.nodes[FOCUS].low&frame.nodes[FOCUS].optional,"invalid root grouping")
    return sorted(indices)


def unique(frame,state,template):
    """Ancestor clades induce the entire projection; incomparable targets induce nothing."""
    groups={}
    for n in template.parent:
        if n==FOCUS: continue
        lo,hi,ways=frame.bounds(n,state)
        if ways==1:
            groups[n]=frame.d.core(n)|lo
    return Index(hierarchy(FOCUS,template.check(),groups))


def masks(layer,frame,base,changes,anchors):
    variants,people=cohorts(anchors,changes)
    direct=frame.demands(base)["split"]
    required=apply(frame,direct,variants)
    universe=(1<<len(variants))-1
    pairs,suspend,yes,no=simultaneous(frame.closure,required,universe)
    bad=0
    for val in pairs.values():bad|=val
    reference={int(r["index"]):int(r["hard_feasible"]) for r in rows(source(G54,"cohorts.tsv.gz")) if r["layer"]==layer and r["policy"]=="split"}
    expected={r["anchor"]:int(r["index"]) for r in rows(source(G54,"index.tsv.gz")) if r["layer"]==layer and r["policy"]=="split"}
    ensure(reference=={i:int(not (bad>>i)&1) for i in people} and expected=={a:i for i,v in people.items() for a in v},"different reference choice")
    for r in rows(source(G54,"variables.tsv.gz")):
        if r["layer"]!=layer or r["policy"]!="split":continue
        i=frame.id[r["node"],r["block"]]
        ensure((yes[i],no[i])==(int(r["forced_in"],16),int(r["forced_out"],16)),"different marginal")
    return people,required,universe,bad,yes,no


def free_edge(frame,state,inside):
    """An unresolved prerequisite between distinct blocks prevents multiplication."""
    def open_(i): return i not in state.yes and i not in state.no
    for i in inside:
        if not open_(i):continue
        for j in frame.closure.edges[i]:
            if frame.key[i][1]!=frame.key[j][1] and open_(j):
                return i,j


def specialize(frame,state,inside,old,fixed=()):
    """Each cut partitions by one binary membership, with a fresh whole-layer solution."""
    pair=free_edge(frame,state,inside)
    if pair is None:
        yield fixed,conditioned(frame,state,old)
        return
    _,j=pair
    for sign in ("out","in"):
        sub=frame.closure.solve(state.requirements|{(j,sign)})
        ensure(sub.feasible and j in (sub.no if sign=="out" else sub.yes),"unrealizable free choice")
        yield from specialize(frame,sub,inside,old,(*fixed,(*frame.key[j],sign)))


def cases():
    d=Design()
    anchors=positions(d)
    original=requirements(source(G40,"blocks.tsv.gz"))
    changed=conditions(d,original)
    old=slices()["g28_working"]
    for (panel,layer,rule),r,space,tree in products():
        if panel!="g40": continue
        frame=Framework(d,layer)
        inside=localize(frame,space)
        people,direct,universe,bad,yes,no=masks(layer,frame,original[layer],changed[layer,"split"],anchors)
        ensure(not any(yes[i] for i in frame.indices[FOCUS]),"unavailable minimum root requires a separate report")
        groups=partition(inside,yes,no,universe)
        print(layer,len(groups),"internal profiles",flush=True)
        output=[]
        for group in groups:
            j=next(bits(group))
            req=[x for x,m in direct.items() if m&(1<<j)]
            state=frame.closure.solve(req,defer=True)
            ensure(state.feasible and all((i in state.yes)==bool(yes[i]&group) and
                       (i in state.no)==bool(no[i]&group) for i in inside),"different internal statuses")
            before=unique(frame,state,space)
            after=list(specialize(frame,state,inside,old))
            for j,(rule,region) in enumerate(after):
                for _,other in after[:j]:
                    ensure(any(set(region.options[b]).isdisjoint(other.options[b]) for b in region.options),"overlapping pieces")
            who={a:not bool((bad>>i)&1) for i in bits(group) for a in people[i]}
            if "" in who:
                ensure(subtrees(before)==subtrees(tree.tree) and len(after)==1 and after[0][1].geometry()==space.geometry(),
                       "zero removal does not restore G42")
            output.append((min(who),who,before,after))
        ensure(sum(len(x[1]) for x in output)==len(anchors),"missing anchors")
        for rep,who,tree_,allowed in sorted(output):
            yield layer,rep,who,tree_,allowed


def compute():
    out=defaultdict(list)
    old={}
    old_groups={}
    seen=set()
    for l,rep,who,tree,regions in cases():
        key={"layer":l,"representative":rep}
        if rep=="": old[l]=regions[0][1];old_groups[l]=subtrees(tree)
        s=sum(space.count for fixed,space in regions)
        original=old[l]
        groups=subtrees(tree)
        overlap=sum(prod(len(set(v)&set(original.options[b])) for b,v in space.options.items()) for fixed,space in regions)
        keep=len(groups&old_groups[l])
        status=(l,frozenset(groups),tuple(space.geometry() for fixed,space in regions))
        ensure(status not in seen,"duplicate representative")
        seen.add(status)
        body=tree.newick()
        out["trees"].append(dict(**key,newick=body,sha256=sha256(body.encode()).hexdigest()))
        out["profiles"].append(dict(**key,conditions=len(who),hard=sum(who.values()),parts=len(regions),placements=s,overlap=overlap,
             missing=original.count-overlap,added=s-overlap,groups=len(groups),removed_branches=len(old_groups[l])-keep,
             added_branches=len(groups)-keep))
        for k in tree.pre:
            if tree.children[k]:
                part=set(tree.descendants(k))
                out["clades"].append(dict(**key,node=k,parent=tree.parent[k],units=",".join(sorted(part))))
        for j,(fixed,space) in enumerate(regions):
            out["regions"].append(dict(**key,part=j,condition=",".join("/".join(v) for v in fixed),placements=space.count))
            for b,v in space.options.items():
                before=original.options[b]
                out["domains"].append(dict(**key,part=j,block=b,owners=",".join(v),gained=",".join(sorted(set(v)-set(before))),
                        lost=",".join(sorted(set(before)-set(v)))))
        for name,feasible in sorted(who.items()):
            out["index"].append(dict(layer=l,anchor=name,hard_feasible=int(feasible),root_feasible=1,
                policy="split" if feasible else "split_deferred",representative=rep,placements=s))
    out["index"].sort(key=lambda v:(LAYERS.index(v["layer"]),v["anchor"]))
    return dict(out)|{"summary.json":dump(dict(version=VERSION,rows={k:len(v) for k,v in out.items()}))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(deliver(a.out or INPUT,compute(),a.out is None))
