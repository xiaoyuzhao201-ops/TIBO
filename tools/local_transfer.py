"""Three prespecified observations plus a fourth jointly registered specimen.

Each locus can be rechecked by inspection of the four off-median components.
Only the component of each of the three specified tips matters to the counts.
"""
import argparse
from collections import Counter
from itertools import product
from math import fsum
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from transfer_tips import content,path,rows,PRIMARY,DATA,ensure,dump,tsv,check_file,METHODS
from score_loci import writer

TARGETS=("k4-s06578","k4-s06577","k4-s06575")
ALTERNATIVES=("s03957","s14439","s18101")
# Fourth leaf in T arm means the R pair is together and vice versa.
CODES=("RR","Ts","Tr","star")
PART=re.compile(r"\d+|[()]")


def resolve(tree,trio,labels):
    """Return a reference ID to pairing code map using an unrooted three-tip median."""
    graph=[[]]
    stack=[0]
    vertex={}
    opposite={}
    for match in PART.finditer(tree):
        item=match[0]
        if item==")":
            stack.pop()
        else:
            v=len(graph)
            p=stack[-1]
            graph.append([p])
            graph[p].append(v)
            if item=="(":
                stack.append(v)
            else:
                leaf=int(item)
                ensure(leaf not in vertex,"duplicate terminal")
                vertex[leaf]=v
                if leaf in labels:
                    opposite[v]=labels[leaf]
    ensure(stack==[0] and len(graph[1])>=4,"bad unrooted tree")
    graph[1].remove(0)
    observed=set(opposite.values())
    if not all(x in vertex for x in trio):
        return observed,None
    # The unique vertex seen on all three pairwise paths.
    def visit(v):
        result=[v]
        while v!=1:
            v=graph[v][0]
            result.append(v)
        return result
    trails=[visit(vertex[x]) for x in trio]
    def line(i,j):
        a,b=trails[i],trails[j]
        both=set(a)&set(b)
        return (set(a)^set(b))|{max(both)}
    centre,=line(0,1)&line(1,2)&line(2,0)
    result={}
    points={vertex[x]:i for i,x in enumerate(trio)}
    for child in graph[centre]:
        samples=[]
        code=3
        todo=[(child,centre)]
        while todo:
            v,p=todo.pop()
            if v in points:
                ensure(code==3,"noncentral split")
                code=points[v]
            elif v in opposite:
                samples.append(opposite[v])
            for u in graph[v]:
                if u!=p:
                    todo.append((u,v))
        result.update((s,code) for s in samples)
    ensure(observed==result.keys(),"lost or duplicated fourth leaf")
    return observed,result


def summarize(items):
    active=[r for r in items if r[1] and sum(r[1])]
    informative=[x for x in active if sum(x[1][:3])]
    def fractions(column):
        return fsum(v[column]/sum(v[:3]) for _,v in informative)/len(informative) if informative else None
    return dict(available=len(active),resolved_loci=len(informative),
                pooled={k:sum(v[j] for _,v in active) for j,k in enumerate(CODES)},
                locus_mean_resolved={k:fractions(i) for i,k in enumerate(CODES[:3])},
                most={k:sum(v[i]>max(v[:i]+v[i+1:3]) for _,v in informative) for i,k in enumerate(CODES[:3])})


def report(people,dest):
    records=list(rows(people))
    focus=[next(r for r in records if r["kew"]==label) for label in TARGETS]
    ensure(tuple(x["nuclear"] for x in focus)==ALTERNATIVES,"wrong paired observations")
    shared=[r for r in records if r["kind"]=="control" and r not in focus]
    ensure(len(shared)==7391,"wrong local reference roster")
    sources={"kew":PRIMARY,**{k:path(k) for k in METHODS}}
    inputs=[content(p/"topologies.tsv.gz","locus\ttree") for p in sources.values()]
    targets={k:tuple(int(x[k]) for x in focus) for k in ("k","z")}
    labels={k:{int(r[k]):int(r["pair"]) for r in shared} for k in ("k","z")}
    audit=[]
    table=[]
    separate={k:[] for k in sources}
    together={p:{k:[] for k in ("kew",p)} for p in METHODS}
    for batch in zip(*inputs,strict=True):
        all_ids={k for k,_ in batch}
        ensure(len(all_ids)==1,"misaligned local loci")
        gene=all_ids.pop()
        test={}
        for key,(_,s) in zip(sources,batch,strict=True):
            side="k" if key=="kew" else "z"
            ids,t=test[key]=resolve(s,targets[side],labels[side])
            counts=[Counter(t.values())[i] for i in range(4)] if t is not None else []
            separate[key].append((gene,counts))
            audit.append(dict(locus=gene,source=key,trio=int(t is not None),visible=len(ids),
                              **{k:counts[i] if counts else "" for i,k in enumerate(CODES)}))
        ids,left=test["kew"]
        for panel in METHODS:
            j,right=test[panel]
            overlap=ids&j
            matched=left is not None and right is not None
            matrix=Counter((left[x],right[x]) for x in overlap) if matched else Counter()
            for k,t in (("kew",left),(panel,right)):
                counted=Counter(t[x] for x in overlap) if matched else Counter()
                together[panel][k].append((gene,[counted[i] for i in range(4)] if matched else []))
            ensure(not matched or sum(matrix.values())==len(overlap),"incomplete local comparison")
            table.append(dict(locus=gene,panel=panel,both=int(matched),fourth=len(overlap),
                **{a+"_"+b:matrix[i,j] if matched else "" for i,a in enumerate(CODES) for j,b in enumerate(CODES)}))
    ensure(len(table)==353*len(METHODS),"wrong local locus count")
    dest.mkdir(exist_ok=True)
    meta=dict(method="matched-fourth-1",inputs=check_file(people),labels=[dict(r) for r in focus],
              codes=dict(RR="rubrum + sp.",Ts="Tetracarpaea + sp.",Tr="Tetracarpaea + rubrum",star="unresolved"),
              single={k:summarize(items) for k,items in separate.items()},
              paired={p:{k:summarize(v) for k,v in opts.items()} for p,opts in together.items()})
    (dest/"summary.json").write_text(dump(meta))
    (dest/"single.tsv").write_text(tsv(audit))
    (dest/"paired.tsv").write_text(tsv(table))
    return meta


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pairs",type=Path,default=DATA/"transfer/contrast.tsv")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"transfer/local")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        folder=a.output or Path(d)/"local"
        print(report(a.pairs,folder)["paired"]["z24"])
        if not a.output:
            for f in folder.iterdir():
                ensure(check_file(f)==check_file(a.verify/f.name),"local comparison differs")
            print("verified")
