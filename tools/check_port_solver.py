"""Exhaustive distance oracle for admissible pruning, the min-plus DP and all ties."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
from random import Random
from struct import pack
from subprocess import run
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_multiple_insertions import paths,quartet,resolutions
from port_optimum import Optimum,compile_solver,ensure


def universe(n):
    labels=[str(i) for i in range(n)]
    terms=list(combinations(labels,4))
    catalog=[]
    for tree in resolutions(frozenset(labels[1:])):
        p=paths(("0",tree))
        sets={sum(1<<int(x) for x in s) for subset in p.values() for s in subset if 1<len(s)<n-1}
        ensure(len(sets)==n-3,"wrong number of internal splits")
        catalog.append((sets,[q.index(quartet(p,q)[1])-1 for q in terms]))
    ensure(len(catalog)==prod(range(3,2*n-4,2)),"missing resolutions")
    return catalog


def compare(catalog,counts,result):
    result.audit(counts)
    best=-1
    ways=0
    for splits,terms in catalog:
        weight=sum(x[j] for x,j in zip(counts,terms,strict=True))
        if weight>best:
            ways=0
            best=weight
            uses=Counter()
        if weight==best:
            ways+=1
            uses.update(splits)
    ensure((best,ways,dict(uses))==(result.score,result.trees,result.uses),"brute-force answer differs")


def grid(n,rng,trials,solver,dest):
    samples=universe(n)
    total=len(samples[0][-1])
    args=[]
    inputs=[]
    genes=5
    groups=[]
    for trial in range(trials):
        grid=[]
        for i in range(genes):
            def values():
                if trial==0 or (trial==1 and i>1):
                    return (5,5,5,12)
                if trial==2:
                    return (0,0,0,0)
                top=rng.choice((3,4,91,2**32-1))
                return tuple(rng.randrange(top) for _ in range(4))
            grid.append([values() for _ in range(total)])
        def aggregate(lines):
            return [tuple(map(sum,zip(*row))) for row in zip(*lines,strict=True)]
        scenarios=[aggregate(grid),aggregate(grid[::2]),aggregate(grid[1::2])]
        scenarios.extend(aggregate(grid[:j]+grid[j+1:]) for j in range(genes))
        groups.append(grid)
        args.append(f"{trial} {n}")
        args.extend(" ".join(map(str,v)) for v in scenarios[0])
        inputs.extend((trial,v) for v in scenarios)
    cells=dest/"counts"
    cells.write_bytes(b"".join(pack("<IIII",*r) for j in range(genes) for panel in groups for r in panel[j]))
    out=run([solver,cells,str(genes),str(total*trials)],input="\n".join(args)+"\n",
            capture_output=False,stdout=-1,text=True,check=True)
    stream=iter(out.stdout.splitlines())
    for i,counts in inputs:
        answer=Optimum(stream)
        ensure((i,n)==(answer.edge,answer.n),"reordered test")
        compare(samples,counts,answer)
    ensure(next(stream,None) is None,"trailing solver output")
    print(n,len(samples),"resolutions",len(inputs),"panels",len(samples)*len(inputs),"evaluated",flush=True)
    return len(samples)*len(inputs)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--sanitize",action="store_true")
    p.add_argument("--seed",type=int,default=142627)
    p.add_argument("--repeat",type=int,default=1)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        compiler=tmp/"solve"
        compile_solver(compiler,a.sanitize)
        rng=Random(a.seed)
        print("complete",sum(grid(n,rng,trials*a.repeat,compiler,tmp)
              for n,trials in zip(range(4,9),(128,80,48,24,6),strict=True)))
