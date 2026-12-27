"""Compare conditioned counts to explicit quartet restrictions in small unrooted trees."""
from itertools import combinations,product
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_poly_regraft import references,shapes,splits,resolution,require


def binary(t):
    return len(t)==3 and all(bifurcating(child) for child in t)


def bifurcating(x):
    return isinstance(x,int) or (len(x)==2 and all(bifurcating(c) for c in x))


def encoded(t,labels):
    return str(labels[t]) if isinstance(t,int) else "("+",".join(encoded(c,labels) for c in t)+")"


def brute(s,t,n,bound):
    x,a=splits(s)
    y,b=splits(t)
    matched=sorted(set(x)&set(y)&set(range(1,bound+1)))
    shared=[i for i in matched if i<=n]
    results={}
    for i in matched:
        refs=[r for r in shared if r!=i]
        counts=[len(refs),0,0,0]
        for subset in combinations(refs,3):
            mask=(1<<i)+sum(1<<j for j in subset)
            r,p=resolution(a,mask),resolution(b,mask)
            require(r,"left should resolve quartet")
            counts[3 if not p else 1+(p!=r)]+=1
        results[i]=counts
    return results


def verify(exe,cases,m,controls,bound,rng):
    x=[0,*rng.sample(range(1,m+1),m)]
    y=[0,*rng.sample(range(1,m+1),m)]
    raw=[f"{m} {m} {controls} {bound}",*(f"{x[i]} {y[i]}" for i in range(1,bound+1))]
    expected={}
    total=0
    for i,(a,b) in enumerate(cases):
        raw.append(f"g{i} {encoded(a,x)}; {encoded(b,y)};")
        active=brute(a,b,controls,bound)
        for k,r in (active or {0:[0]*4}).items():
            expected[f"g{i}",k]=r
            total+=sum(r[1:])
    output=subprocess.check_output([exe],input=("\n".join(raw)+"\n").encode()).decode()
    count=sum(1 for key,i in expected if i!=0)
    for line in output.splitlines():
        key,n,*values=line.split()
        require(list(map(int,values))==expected.pop((key,int(n)),None),line)
    require(not expected,"missing query")
    return len(raw)-1-bound,count,total


def check(exe):
    rng=random.Random(117)
    total=(0,0,0)
    def audit(*args):
        nonlocal total
        result=verify(exe,*args,rng)
        total=tuple(a+b for a,b in zip(total,result))
    for m in range(3,7):
        all_trees=list(shapes(list(range(1,m+1))))
        left=[g for g in all_trees if binary(g)]
        for controls in {m,m-1,3}:
            audit(product(left,all_trees),m,controls,m)
    # Include unused, singly present and jointly missing observations.
    pool=[t for n in range(3,8) for keys in combinations(range(1,8),n) for t in shapes(list(keys))]
    left=[g for g in pool if binary(g)]
    for m in range(1,8):
        for n in sorted({0,m,max(0,m-2)}):
            audit(((rng.choice(left),rng.choice(pool)) for _ in range(500)),7,n,m)
    require(subprocess.check_output([exe],input=b"6 6 1 2\n1 1\n2 2\nempty (1,3,4); (2,5,6);\n")
            ==b"empty\t0\t0\t0\t0\t0\n","missing explicit marker for no common tips")
    invalid=["5 5 2 1\n1 1","4 4 1 2\n1 1\n2 1","4 4 1 2\n1 1\n1 2",
        "4 4 1 2\n1 0\n2 1","4 4 1 2\n1 2\n2 1\ng (1,2,3,4); (1,2,3,4);",
        "4 4 1 2\n1 2\n2 1\ng (1,2,3); (1,2,2);"]
    for data in invalid:
        require(subprocess.run([exe],input=data.encode(),capture_output=True).returncode!=0,"accepted invalid data")
    print(dict(locus_pairs=total[0],queries=total[1],quartets=total[2],invalid=len(invalid)))


if __name__=="__main__":
    with TemporaryDirectory() as d:
        exe=Path(d)/"compare"
        subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",HERE/"paired_tips.cpp","-o",exe],check=True)
        check(exe)
