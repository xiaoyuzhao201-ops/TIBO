"""Enumerate every edge of random small trees and every shared quartet explicitly."""
import argparse
from pathlib import Path
from random import Random
from itertools import combinations
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parent))
from optimize_spr import choose,moved,path
from check_agreement import random_tree,quartets,remap,valid
from regraft import run,compile_cpp,move,insertion_edges,Topology,adjacency,ensure


def check(binary,times,seed,table):
    rng=Random(seed)
    tested=positions=known=ties=gainful=0
    for it in range(times):
        n=rng.randint(4,11)
        roster=list(range(1,n+1))
        rng.shuffle(roster)
        t=random_tree(roster,rng,2,"x")
        pivot=rng.choice(roster)
        base=Topology(adjacency(t),pivot)
        trees=[random_tree(rng.sample(roster,rng.randint(3,n)),rng,3,"") for _ in range(rng.randint(1,9))]
        genes="".join(f"{i+1}\t{v}\n" for i,v in enumerate(trees)).encode()
        maps=[quartets(remap(s)) if s.count(",")>=3 else {} for s in trees]
        before=sum(valid(base,maps))
        q=roster if it%2==0 else rng.sample(roster,rng.randint(1,n))
        result=run(base,q,genes,binary,table,rng.randint(1,n))
        batch,gain,improvable=choose(base,result)
        ensure(sum(valid(moved(base,batch),maps))==before+gain,"interacting moves")
        possible=[(r["gain"],set(path(base,base.adj[r["tip"]][0],r["best_edge"]))) for r in result if r["gain"]]
        ensure(improvable==len(possible),"incorrect number of possible regrafts")
        optimum=0
        for size in range(1,len(possible)+1):
            for group in combinations(possible,size):
                if len(set().union(*(s for g,s in group)))==sum(len(s) for g,s in group):
                    optimum=max(optimum,sum(g for g,s in group))
        ensure(gain==optimum,"missed a better packing")
        matrix={}
        for line in table.read_text().splitlines():
            k,*vals=map(int,line.split("\t"))
            matrix[k]=vals
        ensure(sorted(matrix)==list(range(1,2*n-2)),"incomplete edge table")
        for j,r in enumerate(result):
            x=r["tip"]
            tested+=1
            edges=insertion_edges(base,x)
            ensure(len(edges)==2*n-5,"suppressed edge count")
            scores={}
            codes=set()
            for e in edges:
                m=move(base,x,e)
                scores[e]=sum(valid(m,maps))
                codes.add(m.newick())
            ensure(len(codes)==len(scores),"duplicate placements")
            positions+=len(edges)
            known+=sum(sum(map(len,maps)) for e in edges)
            old=r["original_edge"]
            ensure(scores[old]==before and move(base,x,old).newick()==base.newick(),"wrong original edge")
            for e in matrix:
                expected=scores.get(e,before)-scores[1]
                ensure(matrix[e][j]==expected,f"wrong score for case {it}, {x} at {e}")
            levels=sorted(set(scores.values()),reverse=True)
            gap=levels[0]-levels[1] if len(levels)>1 else None
            count=list(scores.values()).count(levels[0])
            gain=levels[0]-before
            ties+=count>1
            gainful+=gain>0
            ensure(scores[r["best_edge"]]==levels[0] and r["best_count"]==count and r["gap"]==gap and
                   r["gain"]==gain and r["from_pivot"]==before-scores[1] and
                   r["total"]==sum(x in key for d in maps for key in d),"wrong summarized score")
            if gap:
                ensure(scores[r["lower_edge"]]==levels[1],"wrong runner-up")
    print("trees",times,"queries",tested,"positions",positions,"quartet checks",known,
          "ties",ties,"improvable",gainful)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--times",type=int,default=100)
    p.add_argument("--seed",type=int,default=891472)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        binary=a.binary.resolve() if a.binary else Path(d)/"regraft"
        if not a.binary:
            compile_cpp(binary)
        check(binary,a.times,a.seed,Path(d)/"table")
