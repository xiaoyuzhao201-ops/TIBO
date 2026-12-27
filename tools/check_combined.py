"""Exhaustive moves on small random study sets, independent of projection code."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
import random
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from combined_tree import Builder,Panel,balance,variable_counts
from combined_scan import scan,best,proposals
from check_poly_regraft import index,candidates,splits,resolution,observations,require
from free_ports import compile_program,choose,moved
from tibo.systematics.insertion import unpack


def draw(rng,items,poly=False):
    parts=list(items)
    rng.shuffle(parts)
    if poly:
        while len(parts)>3 and rng.random()<.86:
            size=rng.randint(2,len(parts)-2)
            parts=[tuple(parts[:size]),*parts[size:]]
            rng.shuffle(parts)
    else:
        while len(parts)>2:
            parts=[tuple(parts[:2]),*parts[2:]]
            rng.shuffle(parts)
    return tuple(parts)


def tree_of(n,root):
    b=Builder()
    def rec(node):
        return node if isinstance(node,int) else b.join(*map(rec,node))
    return b.finish(rec(root),n)


def rebuild(t):
    def rec(v):
        return v if v>0 else tuple(map(rec,t.children[v]))
    return rec(t.root)


def induced(node,labels):
    if isinstance(node,int):
        return labels.get(node)
    children=[x for x in (induced(v,labels) for v in node) if x]
    return tuple(children) if len(children)>1 else next(iter(children),None)


def brute(tree,panel,data):
    ext=panel.bound
    for i in range(panel.bound-1,len(panel.labels),-1):
        ext=(i,ext)
    tips,edges=splits((induced(tree,panel.labels),ext))
    require(len(tips)==panel.bound,"lost terminal")
    return sum(w for (mask,pair),w in data.items() if resolution(edges,mask)==pair)


def inputs(rng,n,j):
    numbers=rng.sample(range(1,n+1),rng.randint(4,n))
    labels={x:i for i,x in enumerate(numbers,1)}
    m=len(labels)
    bound=m+rng.randint(1,3)
    query=set(numbers)&set(range(3,n+1))
    trees=[]
    opportunities=0
    for _ in range(rng.randint(1,6)):
        locus=rng.sample(range(1,bound+1),rng.randint(4,bound)) if trees else range(1,bound+1)
        trees.append(draw(rng,locus,True))
        for group in combinations(locus,4):
            if sum(i>m for i in group)<=1 and any(labels[x] in group for x in query):
                opportunities+=1
    loci=[("g"+str(i),str(t).replace(" ","")+";") for i,t in enumerate(trees)]
    denominator=variable_counts(loci,{labels[x] for x in query},m,bound)
    require(opportunities==denominator,"bad opportunity count")
    return Panel(j,labels,query,bound,loci,denominator,{}),observations(trees)


def trial(rng,scoring,scanning,result):
    n=rng.randint(5,10)
    t=tree_of(n,draw(rng,range(1,n+1)))
    root=rebuild(t)
    panels={}
    obs={}
    for i in range(rng.randint(2,3)):
        key="s"+str(i)
        panels[key],obs[key]=inputs(rng,n,key)
    views=scan(t,panels,scoring,scanning,{})
    queries=set.union(*(p.queries for p in panels.values()))
    def scores(tree):
        return {k:brute(tree,p,obs[k]) for k,p in panels.items()}
    org=scores(root)
    require(org=={k:sum(r["agree"] for r in v.scores) for k,v in views.items()},"source score")
    nodes,rows=index(root)
    outcomes={}
    for x in queries:
        pos,variants=candidates(nodes,rows,x)
        outcomes[x]=pos,{i:scores(tree) for i,tree in variants.items()}
    rank={k:i for i,k in enumerate(t.pre,1)}
    require(all(rank[t.parent[x]]==v[0] for x,v in outcomes.items()),"parent mapping")
    for model in ("pooled","balanced","random"):
        weights=balance(panels,model) if model!="random" else {k:rng.randint(1,10**32) for k in panels}
        table=list(proposals(t,queries,weights,views))
        for r in table:
            x=r["tip"]
            pos,variants=outcomes[x]
            scores_by_edge={i:sum(weights[k]*(cur[k]-v) for k,v in org.items())
                            for i,cur in variants.items()}
            peak=max(scores_by_edge.values())
            optimal={i for i,s in scores_by_edge.items() if s==peak}
            require(r["original"]==pos and r["best_edge"]==min(optimal) and r["gain"]==peak and
                    unpack(r["best"])==optimal and r["ties"]==len(optimal),"combined optimum")
            for k,v in org.items():
                require((r[k] or 0)==variants[min(optimal)][k]-v,"one-study change")
            omitted=set(range(1,len(nodes)))-variants.keys()
            *_,full=best(x,weights,views,omitted,True)
            if full is not None:
                require(all(full[i-1]==s for i,s in scores_by_edge.items()),"joint move vector")
                result["joint_scores"]+=len(scores_by_edge)
            result["moves"]+=len(scores_by_edge)
            result["ties"]+=int(len(optimal)>1)
        selected,gain,positive=choose(t,table)
        if selected:
            changed=scores(rebuild(moved(t,selected)))
            require(all(changed[k]==s+sum(r[k] or 0 for r in selected) for k,s in org.items()),"path batch")
            require(positive and gain==sum(weights[k]*(changed[k]-v) for k,v in org.items()),"wrong step")
            result["multiple"]+=int(len(selected)>1)
        else:
            require(not positive and all(not r["gain"] for r in table),"stopped early")
            result["stationary"]+=1
    result["cases"]+=1


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times",type=int,default=240)
    parser.add_argument("--seed",type=int,default=181027)
    a=parser.parse_args()
    with TemporaryDirectory() as tmp:
        score=Path(tmp)/"whole"
        scanbin=Path(tmp)/"scan"
        compile_program("poly_agreement",score)
        compile_program("poly_regraft",scanbin)
        rng=random.Random(a.seed)
        results=Counter()
        for _ in range(a.times):
            trial(rng,score,scanbin,results)
        print(dict(results))
