"""Direct four-point audit of the global binary-vs-polytomy quartet score."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_polytomy import all_trees,newick,shuffled,edge_paths,check,decode
from check_agreement import random_tree
from restrict_loci import restrict,restrict_splits,parse_tree


def classify(path,tips):
    a,b,c,d=(path[i] for i in tips)
    d1=len(a^b)+len(c^d)
    d2=len(a^c)+len(b^d)
    d3=len(a^d)+len(b^c)
    if d1==d2==d3:
        return 0
    if d1<d2==d3:
        return 1
    if d2<d1==d3:
        return 2
    if d3<d1==d2:
        return 3
    raise ValueError("four-point inequality")


def cases(rng,iterations):
    for n in range(4,8):
        s=random_tree(list(range(1,n+1)),rng,3,"")
        for t in all_trees(n):
            yield s,newick(t)+";"
    for j in range(iterations):
        n=rng.randint(4,16)
        ids=rng.sample(range(1,50),n)
        s=random_tree(ids,rng,3,"")
        if j%10==0:
            yield s,s
        else:
            t=shuffled(rng,rng.sample(ids,rng.randint(4,n)),False)
            yield s,newick(t)+";"


def verify(binary,times,seed):
    rng=Random(seed)
    inputs=["49"]
    selected=["49"]
    detailed=[]
    expected=[]
    count=Counter()
    for i,(a,b) in enumerate(cases(rng,times)):
        inputs.append(f"{i} {a} {b}")
        left=edge_paths(decode(a))
        right=edge_paths(decode(b))
        result=[0,0,0]
        local={v:[0,0,0] for v in sorted(right)}
        for q in combinations(sorted(right),4):
            x,y=classify(left,q),classify(right,q)
            check(x>0,"nonbinary reference")
            which=2 if not y else int(x!=y)
            result[which]+=1
            for v in q:
                local[v][which]+=1
        short=restrict(a,{x:x for x in right})
        selected.append(f"{i} {short} {b}")
        detailed.append([i,len(right),*result,sum(result)])
        detailed.extend([i,v,*counts,sum(counts)] for v,counts in local.items())
        full,splits=set(),set()
        parse_tree(a,49,full)
        check(parse_tree(short,49,splits)==right.keys() and restrict_splits(full,set(right))==splits,
              "restricting a binary tree changed a split")
        keep=set(rng.sample(sorted(right),rng.randint(3,len(right))))
        full,splits=set(),set()
        parse_tree(b,49,full)
        short=restrict(b,{x:x for x in keep})
        check(parse_tree(short,49,splits)==keep and restrict_splits(full,keep)==splits,
              "restricting a polytomy changed a split")
        expected.append([i,len(right),*result,sum(result)])
        count.update(pairs=1,agree=result[0],conflict=result[1],unresolved=result[2],quartets=sum(result))
    out=subprocess.check_output([binary],input=("\n".join(inputs)+"\n").encode("ascii"))
    for row,truth in zip(out.splitlines(),expected,strict=True):
        check(list(map(int,row.split()))==truth,f"quartet error {row!r} vs {truth}")
    for wrong in ("","5\n","5\nA (1,2,(3,4)); (1,2,3,5);","4\nA (1,2,3,4); (1,2,3,4);",
                  "4\nA (1,2,(3,4)); (1,2,3);","4\nA (1,2,(3,4)); (1,2,3,3);"):
        run=subprocess.run([binary],input=wrong.encode(),capture_output=True)
        check(run.returncode==1 and run.stderr.startswith(b"poly_agreement:"),"invalid pair accepted")
    raw=subprocess.check_output([binary,"--terminals"],input=("\n".join(selected)+"\n").encode()).decode()
    for row,truth in zip(raw.splitlines(),detailed,strict=True):
        check(list(map(int,row.split()))==truth,f"terminal count error {row!r} vs {truth}")
    print(dict(count),"terminal comparisons",len(detailed)-len(expected))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--times",type=int,default=1800)
    p.add_argument("--seed",type=int,default=942306)
    args=p.parse_args()
    with TemporaryDirectory() as d:
        binary=args.binary.resolve() if args.binary else Path(d)/"score"
        if not args.binary:
            subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",str(HERE/"poly_agreement.cpp"),"-o",binary],check=True)
        verify(binary,args.times,args.seed)
