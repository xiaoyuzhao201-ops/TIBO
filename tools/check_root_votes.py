"""Enumerate every eligible quartet at every edge of random ingroup trees."""
import argparse
from array import array
from itertools import combinations
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_agreement import random_tree
from check_polytomy import shuffled,newick,decode,edge_paths,check
from check_insertion import placements
from crown_series import attach,within
from score_inferred import flowering
from check_poly_agreement import classify
from root_votes import Topology,adjacency,reduced,split,masks


def check_roots(exe,tmp,times,seed):
    rng=Random(seed)
    scanned=equations=tests=cases=0
    for it in range(times):
        n=rng.randint(3,9)
        q=rng.randint(1,4)
        order=rng.sample(range(1,n+1),n)
        t=random_tree(order,rng,2,"x")
        ref=Topology(adjacency(f"({t[:-1]},x{n+1});"),n+1)
        root=decode(ref.newick())[0]
        ids=reduced(ref)
        code=masks(ref)
        check(len(ids)==len({split(ref,i,code) for i in ids})==2*n-3,"wrong edge projection")
        full=(1<<n)-1
        for j in ids:
            updated=attach(ref,j,n,q)
            _,direct=flowering(updated,n=n,series=11)
            check(len(direct)==n-2,"incorrect boundary projection")
            side=split(ref,j,code)
            for v in code.values():
                if 1<v.bit_count()<n:
                    check(within(v,side,full)==(v not in direct),"wrong orientation under root shift")
                    cases+=1
        genes=[shuffled(rng,rng.sample(range(1,n+q+1),rng.randint(3,n+q)),False)
               for _ in range(rng.randint(1,9))]
        raw=str(n+q)+" "+str(len(ref.spec))+"\n"+"".join(f"{p} {j}\n" for p,j in ref.spec)
        raw+="".join(f"{i+1} {newick(x)};\n" for i,x in enumerate(genes))
        output=tmp/"cell"
        info=subprocess.check_output([exe,output],input=raw.encode()).decode().splitlines()
        matrix={}
        with output.open("rb") as stream:
            for line in info:
                j,x,d,high,low=map(int,line.split())
                arr=array("q")
                arr.fromfile(stream,2*n)
                matrix[j,x]=(d,high,low,list(arr[1:]))
            check(not stream.read(),"excess scores")
        for x in range(n+1,n+q+1):
            refs=list(placements(root,[],x))
            for i,g in enumerate(genes,1):
                paths=edge_paths(g)
                keys=[v for v in order if v in paths]
                if x not in paths or len(keys)<3:
                    check((i,x) not in matrix,"scored missing quartet")
                    continue
                trips=[(*r,x) for r in combinations(keys,3)]
                target=[classify(paths,tr) for tr in trips]
                values=[sum(classify(r,tr)==v for tr,v in zip(trips,target,strict=True)) for r in refs]
                deltas=[v-values[0] for v in values]
                check((len(trips),max(deltas),min(deltas),deltas)==matrix.pop((i,x)),"incorrect root result")
                tests+=len(values)*len(trips)
                equations+=len(values)
                scanned+=1
        check(not matrix,"unexpected sampled label")
    print("trees",times,"eligible",scanned,"scores",equations,"quartet comparisons",tests,"orientation comparisons",cases)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--times",type=int,default=320)
    p.add_argument("--seed",type=int,default=4617)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/"votes"
        subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"root_votes.cpp"),"-o",exe],check=True)
        check_roots(exe,tmp,a.times,a.seed)
