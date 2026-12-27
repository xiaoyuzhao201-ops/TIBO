"""Whole small-tree enumeration, all roots, all exterior resolutions and all tied optima."""
import argparse
from collections import Counter
from pathlib import Path
from random import Random
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_partitions import solutions,random_tree,remap,quartets
from boundary_space import BoundarySpace,PartitionSpace,project,compile_rotations,ensure
from expanded_search import trace,neighbourhood,splits


def check(times,rng,binary):
    valid=tested=tied=cells=rotations=0
    for j in range(times):
        n=5+j%3
        m=rng.randint(3,n-2)
        pivot=rng.randint(m+1,n)
        tips=list(range(1,n+1))
        full=(1<<m)-1
        cases=solutions(n,pivot)
        eligible=[r for r in cases if full in r[2]]
        pools=rng.sample(eligible,k=rng.randint(1,len(eligible)))
        if j%4==1:
            pools=eligible
        allowed=project(set().union(*(r[2] for r in pools)),m)
        fit=BoundarySpace(n,allowed,m,pivot)
        ordinary=PartitionSpace(n,set(fit.mask))
        ensure(ordinary.mask==fit.mask and ordinary.children==fit.children,"not a complete rotation space")
        genes=[]
        expect=Counter()
        for i in range(rng.randint(1,6)):
            tree=random_tree(rng.sample(tips,rng.randint(4,n)),rng,3,"")
            genes.append(f"{i+1}\t{tree}\n")
            expect.update(quartets(remap(tree)).items())
        buf="".join(genes).encode()
        fit.score(binary,buf)
        fit.solve(pivot)
        scores=[]
        tested+=len(cases)
        for t,counts,masks in cases:
            accept=full in masks and project(masks,m)<=allowed
            ensure(accept==(masks<=fit.lookup.keys()),"wrong tree membership")
            if not accept:
                continue
            value=sum(expect[k] for k in counts.items())
            cells+=len(counts)
            ensure(fit.rescore(t)==value,"rotated scores differ")
            scores.append((value,masks))
        top=max(x for x,s in scores)
        wins=[s for x,s in scores if x==top]
        used=Counter(x for s in wins for x in s)
        ensure(top==fit.optimum and fit.counts[-1]==len(wins) and
               fit.uses==[used[v] for v in fit.mask],"wrong maximizing forest")
        roots=list(fit.roots())
        ensure(sum(k for _,_,k in roots)==len(wins),"root count")
        for x,y,count in roots:
            ensure(x|y==full and x&y==0 and count==sum(x in s and y in s for s in wins),"wrong root")
        variants=[trace(fit,pivot,i) for i in range(len(wins))]
        expected=set().union(*(splits(v,True)[0] for v in variants))
        ensure({frozenset(splits(v)[0]) for v in variants}==set(wins) and
               neighbourhood(fit)-fit.lookup.keys()==expected-fit.lookup.keys(),"tied expansion")
        rotations+=fit.count
        valid+=len(scores)
        tied+=len(wins)>1
    print("cases",times,"all",tested,"eligible",valid,"quartet comparisons",cells,
          "partitions",rotations,"nonunique",tied)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--times",type=int,default=240)
    p.add_argument("--seed",type=int,default=932714)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        exe=Path(d)/"check"
        compile_rotations(exe)
        check(a.times,Random(a.seed),exe)
