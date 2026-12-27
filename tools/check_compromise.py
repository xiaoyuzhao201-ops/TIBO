"""Independent exact audit by enumerating the extreme rays of every score cone."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from itertools import combinations,product
from math import gcd
from pathlib import Path
from random import Random
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from tibo.systematics import DATA,rows,ensure
from tibo.systematics.compromise import skyline,winners
from tibo.systematics.insertion import unpack


def primitive(v):
    g=gcd(*v)
    return tuple(i//g for i in v)


def rays(point,cloud):
    size=len(point)
    axis=[tuple(int(i==j) for i in range(size)) for j in range(size)]
    normals=axis+[tuple(a-b for a,b in zip(point,v,strict=True)) for v in cloud if v!=point]
    def extreme(active):
        if size==1:
            return (1,)
        if size==2:
            (a,b),=active
            return (b,-a)
        (a,b,c),(x,y,z)=active
        return (b*z-c*y,c*x-a*z,a*y-b*x)
    result=set()
    for active in combinations(normals,size-1):
        vector=extreme(active)
        if not any(vector):
            continue
        for sign in (-1,1):
            w=tuple(x*sign for x in vector)
            if min(w)>=0 and all(sum(a*b for a,b in zip(w,d,strict=True))>=0 for d in normals):
                result.add(primitive(w))
    return result


def proof(cloud):
    truth={p for p in cloud if not any(q!=p and all(a>=b for a,b in zip(q,p,strict=True)) for q in cloud)}
    front=skyline(cloud)
    ensure(set(front)==truth,"Pareto mismatch")
    values=winners(front)
    for p in front:
        exact=rays(p,truth)
        weight,region=values[p]
        valid=bool(exact) and all(max(axis)>0 for axis in zip(*exact))
        ensure(exact==set(region) and valid==bool(weight),"incorrect score cone "+str((cloud,p,region,exact)))
        if weight:
            ensure(min(weight)>0 and all(sum((a-b)*w for a,b,w in zip(p,q,weight,strict=True))>=0 for q in cloud),
                   "invalid linear witness")
    return len(truth)


def small(n):
    rng=Random(220443)
    cases=points=0
    for shape in ((4,),(3,3),(2,2,2)):
        cloud=list(product(*map(range,shape)))
        for m in range(1,len(cloud)+1):
            for v in combinations(cloud,m):
                points+=proof(v)
                cases+=1
    for _ in range(n):
        d=rng.choice((2,3))
        upper=rng.choice((4,50,2**60))
        dataset=[tuple(rng.randrange(-upper,1) for _ in range(d)) for _ in range(rng.randint(1,15))]
        points+=proof(dataset)
        cases+=1
    print(cases,"small clouds",points,"undominated vectors",flush=True)


def archive(folder):
    profiles=terms=0
    for path in sorted(folder.glob("*-frontier.tsv.gz")):
        groups=defaultdict(list)
        for r in rows(path):
            groups[r["unit"],r["panels"]].append(r)
        for records in groups.values():
            targets=[tuple(map(int,r["scores"].split(","))) for r in records]
            ensure(len(set(targets))==len(targets),"repeated vector")
            used=set()
            for r,p in zip(records,targets,strict=True):
                exact=rays(p,targets)
                witness=tuple(map(int,r["weights"].split(","))) if r["weights"] else ()
                vertices={tuple(map(int,w.split(","))) for w in r["vertices"].split(";") if w}
                support=bool(exact) and all(max(axis)>0 for axis in zip(*exact))
                ensure(exact==vertices and support==bool(witness),"incorrect published cone")
                if witness:
                    ensure(min(witness)>0 and all(sum((a-b)*w for a,b,w in zip(p,q,witness,strict=True))>=0
                           for q in targets),"published score not optimal")
                occupied=unpack(r["locations"])
                ensure(occupied and not used&occupied and len(occupied)==int(r["edges"]),"incorrect score preimage")
                used|=occupied
                terms+=1
            profiles+=1
    ensure(profiles,"no profiles")
    print(profiles,"real profiles",terms,"real score cones")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--times",type=int,default=1000)
    p.add_argument("--fits",type=Path,default=DATA/"compromise/g10/fits")
    p.add_argument("--small-only",action="store_true")
    a=p.parse_args()
    small(a.times)
    if not a.small_only:
        archive(a.fits)
