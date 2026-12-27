"""Exhaust small unrooted topologies to check objective, ties and traceback."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_agreement import random_tree,quartets,remap
from partition_search import PartitionSpace,splits,Topology,adjacency,ensure,ROOT


@lru_cache(None)
def every(ingroup):
    """List rooted binary trees using a distinct first leaf at each split."""
    if len(ingroup)==1:
        return ((f"x{ingroup[0]}",frozenset([ingroup])),)
    items=[]
    for k in range(len(ingroup)-1):
        for extra in combinations(ingroup[1:],k):
            a=(ingroup[0],*extra)
            b=tuple(x for x in ingroup if x not in a)
            for x,left in every(a):
                for y,right in every(b):
                    items.append((f"({x},{y})",left|right|{ingroup}))
    return tuple(items)


@lru_cache(None)
def solutions(n,pivot):
    samples=tuple(i for i in range(1,n+1) if i!=pivot)
    choices=[]
    for nw,sets in every(samples):
        tree=Topology(adjacency(f"({nw},x{pivot});"),pivot)
        actual=frozenset(sum(2**(x-1) for x in vertices) for vertices in sets)
        ensure(actual==splits(tree)[0],"wrong cluster masks")
        choices.append((tree,quartets(tree.adj),actual))
    ensure(len(choices)==prod(range(3,n*2-4,2)),"missing exhaustive topology")
    return choices


def check(binary,times,seed):
    rng=Random(seed)
    tested=tied=navailable=nvalid=complete=0
    for i in range(times):
        n=4+(i%4)
        pivot=rng.randint(1,n)
        options=solutions(n,pivot)
        navailable+=len(options)
        selected=rng.sample(options,k=rng.randint(1,min(5,len(options))))
        allowed=set()
        for tree,_,_ in selected:
            allowed.update(splits(tree,rng.choice([False,True]))[0])
        if i%3==0:
            complete+=1
            allowed=set().union(*(u for t,q,u in options))
        genes=[]
        expect=Counter()
        for j in range(1 if i%5==1 else rng.randint(2,11)):
            gene=random_tree(rng.sample(range(1,n+1),rng.randint(4,n)),rng,3,"")
            genes.append(f"{j+1}\t{gene}\n")
            expect.update(quartets(remap(gene)).items())
        space=PartitionSpace(n,allowed)
        space.score(binary,"".join(genes).encode())
        best=space.solve(pivot)
        ensure(space.twice==2*sum(expect.values()),"quartet denominator")
        scores=[]
        for tree,q,masks in options:
            if not masks<=allowed:
                continue
            nvalid+=1
            value=sum(expect[k] for k in q.items())
            ensure(space.rescore(tree)==value,"wrong per tree objective")
            scores.append((value,masks))
        goal=max(v for v,s in scores)
        wins=[s for v,s in scores if v==goal]
        usage=Counter(x for s in wins for x in s)
        ensure(space.optimum==goal and space.counts[-1]==len(wins) and
               [usage[m] for m in space.mask]==space.uses and splits(best)[0] in wins,
               "wrong maximum, tie count, forced set or traceback")
        tied+=len(wins)>1
        tested+=1
    print("seed",seed,"trials",tested,"fully open",complete,"all trees",navailable,
          "allowed trees",nvalid,"tied optima",tied)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--times",type=int,default=60)
    p.add_argument("--seed",type=int,default=130582)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        binary=a.binary.resolve() if a.binary else Path(d)/"value"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(ROOT/"tools/partition_values.cpp"),
                            "-o",str(binary)],check=True)
        check(binary,a.times,a.seed)
