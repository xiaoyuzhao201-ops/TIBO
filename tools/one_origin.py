"""Topology-only certificates for the one-entry loss counts on the constrained marine profiles.

A single gain starting from state zero is cheapest on the incoming edge
of the positive MRCA. Every maximal descendent side branch with observed
negatives and no positives needs a loss. A set of mutually separated,
forced-inside negatives is a certificate independent of any cost ratio.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.systematics import DATA,rows,tsv,check_file,ensure
from tibo.systematics.common import Profile,strict,implication
from tibo.systematics.tree import Index
from tibo.systematics.insertion import register
from tibo.joint_science import _impose
from tibo.joint import frontiers,classes
from constrained_marine import TRIALS,CASES


def load(folder):
    groups=defaultdict(list)
    for r in rows(folder/"profile.tsv"):
        groups[r["study"]].append(dict(id=r["id"],sample=r["unit"],parent=r["parent"]))
    sources={s:Index(records) for s,records in groups.items()}
    coding={r["unit"]:int(r["state"]) for r in rows(folder/"coding.tsv")
            if r["field"]=="marine" and r["scope"]=="all"}
    return sources,sorted(k for k,v in coding.items() if v),sorted(k for k,v in coding.items() if not v)


def proof(sources,pos,neg):
    inside={}
    separate={}
    for study,t in sources.items():
        active=[x for x in pos if x in t.leaf]
        other=[x for x in neg if x in t.leaf]
        if not active:
            continue
        for x in other:
            if x in inside or len(active)<2:
                continue
            top=t.mrca(active)
            if not t.bounds[top][0]<=t.position[x]<=t.bounds[top][1]:
                continue
            # A positive pair separating x from the far side forces x inside.
            y=next((z for z in active if t.mrca((x,z))!=top),None)
            if y is not None:
                outside=next(z for z in active if t.mrca((x,z))==top)
                inside[x]=dict(tree=study,a=x,b=y,c=outside)
        for x,y in combinations(other,2):
            if (x,y) in separate:
                continue
            top=t.mrca((x,y))
            a,b=t.bounds[top]
            for z in active:
                if a<=t.position[z]<=b:
                    if t.mrca((x,z))!=top:
                        separate[x,y]=dict(tree=study,a=x,b=z,c=y)
                        break
                    if t.mrca((y,z))!=top:
                        separate[x,y]=dict(tree=study,a=y,b=z,c=x)
                        break
    return inside,separate


def clique(eligible,witnesses):
    """A branch and bound search over distinct closed neighbourhoods."""
    graph={x:set() for x in eligible}
    for x,y in witnesses:
        if x in graph and y in graph:
            graph[x].add(y)
            graph[y].add(x)
    best=()
    def visit(prefix,available):
        nonlocal best
        if len(prefix)>len(best):
            best=prefix
        while len(prefix)+len(available)>len(best):
            candidates=sorted(available,key=lambda k:(-len(graph[k]&available),k))
            x=candidates[0]
            available.remove(x)
            # y cannot beat x if all its neighbours (in this subproblem)
            # are also neighbours of x. Skip the symmetric branch through y.
            visit((*prefix,x),graph[x]&available)
            available.difference_update({y for y in available-graph[x] if graph[y]&available<=graph[x]})
    visit((),set(graph))
    return tuple(sorted(best))


def losses(t,pos,neg):
    top=t.mrca(pos)
    ensure(top!=t.root,"all positives span the root")
    contains={v for u in pos for v in t.path(t.leaf[u])}
    extra=set(t.descendants(top))&set(neg)
    muted=defaultdict(list)
    for u in sorted(extra):
        edge=t.leaf[u]
        while t.parent[edge] not in contains:
            edge=t.parent[edge]
        muted[edge].append(u)
    return top,dict(muted)


def binary(t):
    """Keep every BUILD group, resolving multifurcations for a constructive example."""
    result=[]
    for k in t.pre:
        if k==t.root:
            result.append(dict(id=k,sample="",parent=""))
        parent=k
        for j,x in enumerate(t.children[k]):
            if 0<j<len(t.children[k])-1:
                child=k+"."+str(j)
                result.append(dict(id=child,sample="",parent=parent))
                parent=child
            result.append(dict(id=x,sample=t.records[x]["sample"],parent=parent))
    return Index(result)


def certify(folder,pos,neg,sources,results):
    """A clique of directly forced negatives is a lower bound on any losses.

    Each negative-only offshoot from the positive paths in the kernel will
    remain a clade in any compatible refinement. Some can disappear from
    the positive MRCA or combine, but an already protected offshoot can
    never be split by an intervening positive. This gives an upper bound.
    """
    inside,separate=proof(sources,pos,neg)
    selected=clique(inside,separate)
    p=Profile(sources)
    build=Index(p.build())
    t=binary(build)
    p.verify(t)
    top,lost=losses(t,pos,neg)
    kernel,_,_=strict(p,build)
    root,protected=losses(kernel,pos,neg)
    bound=len(selected)
    ensure(bound==len(lost)==len(protected),"open gap between entry bounds")
    for u in selected:
        results["certificate"].append(dict(trial=folder.name,kind="inside",**inside[u]))
    for a,b in combinations(selected,2):
        results["certificate"].append(dict(trial=folder.name,kind="separated",**separate[a,b]))
    for edge,group in protected.items():
        chosen,=set(group)&set(selected)
        members=sorted(kernel.descendants(edge))
        ensure(not set(members)&set(pos),"positive within a negative clade")
        results["offshoots"].append(dict(trial=folder.name,mrca=root,branch=edge,selected=chosen,
            negative_count=len(group),negative=",".join(group),members=",".join(members)))
    # Check against the independent costs at the high-gain end of the frontier.
    last={r["pairs"] for r in rows(folder/"ratios.tsv") if r["field"]=="marine" and r["scope"]=="all"
          and r["root"]=="0" and r["upper"]=="infinity"}
    ensure(last=={"1/"+str(bound)},"different one-entry cost")
    results["single"].append(dict(trial=folder.name,positive=len(pos),negative=len(neg),
        guaranteed_inside=len(inside),separated_pairs=len(separate),lower=bound,kernel_upper=len(protected),
        example=len(lost),positive_mrca=root,positive_mrca_members=kernel.n(root),example_mrca=top))
    print(folder.name,bound,"exits",flush=True)


def scenarios(pr,pos,neg,terms):
    obs=dict.fromkeys(pos,1)|dict.fromkeys(neg,0)
    curves=frontiers(pr,obs)
    ensure(all(any(x==1 for x,y in f[0]) for f in curves),"infeasible single origin")
    return dict(possible=",".join(implication(pr,terms)["possible"]),signatures=len(curves),
                exits=",".join(map(str,sorted({y for f in curves for x,y in f[0] if x==1}))),
                equals=" | ".join(str(c)+"="+" ".join(str(x)+"/"+str(y) for x,y in pairs)
                                  for c,_,pairs in classes(curves)),
                root_zero=" | ".join(" ".join(str(x)+"/"+str(y) for x,y in f)
                                     for f in sorted({x[0] for x in curves})))


def release(case,src,anchors,pos,neg,terms,results):
    """Undo the one shared constraint and check the local alternative resolutions."""
    alt={}
    ref=set(src["kew4"].descendants("i10-n00205"))
    for study,t in src.items():
        target=ref&t.leaf.keys()
        if len(target)<2:
            continue
        # Include the entire projected edge even if a chain was created by insertions.
        ks=[j for j in t.pre if t.children[j] and j!=t.root and
            set(t.descendants(j))&anchors==target]
        if not ks:
            continue
        alt[study]=Index(t.contraction(t.records.keys()-set(ks)))
        for k in ks:
            results["projected"].append(dict(trial=case,study=study,edge=k,n=t.n(k),anchors=len(target),
                members=",".join(sorted(t.descendants(k)))))
    ensure(set(alt)=={"kew4","z24","chen"},"changed constraint projection")
    n=1<<len(alt)
    for mask in range(n):
        drop=[k for j,k in enumerate(alt) if mask>>j&1]
        pr=Profile({**src,**{k:alt[k] for k in drop}})
        cols=dict(trial=case,contracted=",".join(drop))
        results["relaxed"].append(dict(**cols,added="",**scenarios(pr,pos,neg,terms)))
        if mask==n-1:
            x,y,z=terms
            for text,triple in [("ab|c",(x,y,z)),("ac|b",(x,z,y)),("bc|a",(y,z,x))]:
                results["relaxed"].append(dict(**cols,added=text,**scenarios(_impose(pr,triple),pos,neg,terms)))


def run(folder,out):
    units,_=register()
    anchors={r["kew4"]:u for u,r in units.items() if r["kew4"]}
    terms=tuple(anchors[k] for k in ("k4-s00100","k4-s00090","k4-s00102"))
    results=defaultdict(list)
    for case in TRIALS:
        sub=folder/case
        sources,pos,neg=load(sub)
        certify(sub,pos,neg,sources,results)
        if case=="chen":
            continue
        ensure(set(terms[:2])<=set(neg) and terms[2] in pos,"unexpected state")
        state=scenarios(Profile(sources),pos,neg,terms)
        results["example"].append(dict(trial=case,**dict(zip("abc",terms)),**state))
        if case in CASES:
            release(case,sources,set(anchors.values()),pos,neg,terms,results)
    for key,data in results.items():
        (out/(key+".tsv")).write_text(tsv(data))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path,default=DATA/"marine/g10")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--verify",type=Path,default=DATA/"diagnoses/stratiotes")
    a=parser.parse_args()
    with TemporaryDirectory() as tmp:
        out=a.output or Path(tmp)
        out.mkdir(parents=True,exist_ok=True)
        run(a.folder,out)
        if not a.output:
            for f in out.iterdir():
                ensure(check_file(f)==check_file(a.verify/f.name),"changed "+f.name)
            print("verified")
