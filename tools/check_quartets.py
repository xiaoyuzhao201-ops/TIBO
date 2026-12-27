"""Audit the C++ virtual-tree engine by exhaustive four-point distances on small random cases."""
import argparse
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from score_loci import RECORD,compile_binary


def newick(t):
    return "("+",".join(map(newick,t))+")" if type(t)==tuple else str(t)


def tree(rng,seq,final=2):
    pool=list(seq)
    while len(pool)>final:
        a=pool.pop(rng.randrange(len(pool)))
        b=pool.pop(rng.randrange(len(pool)))
        pool.append((a,b))
    rng.shuffle(pool)
    return tuple(pool)


def reference(t):
    # Numeric terminal names are assigned independently along the DFS.
    spec=[]
    labels=[]
    tipsets=[]
    child=[]
    def visit(x,p):
        k=len(spec)
        spec.append((p,len(labels)+1 if type(x)!=tuple else 0))
        tipsets.append(set())
        child.append([])
        if type(x)!=tuple:
            labels.append(x)
            tipsets[k]={len(labels)}
        else:
            for subtree in x:
                i=visit(subtree,k+1)
                child[k].append(i)
                tipsets[k].update(tipsets[i])
        return k
    visit(t,0)
    groups=[]
    for k,(p,tip) in enumerate(spec):
        if p and not tip:
            i,j=child[k]
            groups.append((tipsets[i],tipsets[j],tipsets[p-1]-tipsets[k],tipsets[p-1]))
    return "".join(f"{p} {t}\n" for p,t in spec),groups


def brute(gene,groups):
    paths={}
    def recur(subtree,path):
        if type(subtree)!=tuple:
            paths[subtree]=path
        else:
            for i,sub in enumerate(subtree):
                recur(sub,path+(i,))
    recur(gene,())
    recorded=set(paths)
    d={}
    for a,b in combinations(paths,2):
        x,y=paths[a],paths[b]
        same=0
        for i,j in zip(x,y):
            if i!=j:
                break
            same+=1
        d[a,b]=d[b,a]=len(x)+len(y)-2*same
    for a,b,c,p in groups:
        observed=(a&recorded,b&recorded,c&recorded,recorded-p)
        counted=[0,0,0]
        for i,j,k,l in product(*observed):
            s=(d[i,j]+d[k,l],d[i,k]+d[j,l],d[j,k]+d[i,l])
            if s.count(min(s))!=1:
                raise ValueError("unresolved synthetic quartet")
            counted[s.index(min(s))]+=1
        yield (*map(len,observed),*counted)


def audit(binary,seed,times):
    tested=genes=quartets=0
    classes=Counter()
    rng=Random(seed)
    for i in range(times):
        n=rng.randrange(3,21)
        bound=n+rng.randrange(0,5)
        ref=tree(rng,range(n))
        spec,groups=reference(ref)
        text=f"{bound} {n*2-1}\n"+spec
        wanted=[]
        for j in range(28):
            obs=list(range(1,bound+1))
            if j:
                obs=rng.sample(obs,rng.randint(3,bound))
            t=tree(rng,obs,3)
            genes+=1
            text+=f"{j} {newick(t)};\n"
            wanted.extend(brute(t,groups))
        got=subprocess.run([str(binary)],input=text.encode(),stdout=subprocess.PIPE,check=True).stdout
        for k,(x,y) in enumerate(zip(RECORD.iter_unpack(got),wanted,strict=True)):
            if x!=y:
                raise ValueError((seed,i,k,x,y,text))
            tested+=1
            count=sum(y[4:])
            quartets+=count
            classes["missing" if not count else "mixed" if max(y[4:])<count else str(y[4:].index(count)+1)]+=1
    print("independent 4-point counts",seed,times,genes,tested,quartets,dict(classes))


def rejected(binary):
    prefix=b"6 7\n0 0\n1 0\n2 1\n2 2\n1 0\n5 3\n5 4\n"
    for text in [prefix,prefix.replace(b"2 2",b"2 3")+b"g (1,2,3);",
                 prefix.replace(b"5 4",b"2 4")+b"g (1,2,3);",*(prefix+b"g "+s for s in (
                     b"(1,2);",b"(1,1,3);",b"(1,2,3,4);",b"(1,(2,3,4),5);",
                     b"(0,1,2);",b"(1,2,7);",b"(1,2,3)",b"((1,2),3,4",b"((2,3),5,6)1;",
                     b"(1,,2,3);",b"(01,2,3);",b"((1,2),3,4);;"))]:
        result=subprocess.run([str(binary)],input=text,capture_output=True)
        if result.returncode!=1 or not result.stderr.startswith(b"quartets:"):
            raise ValueError("accepted invalid tree or crashed: "+repr(text))
    print("invalid syntax and inconsistent label sets rejected")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed",type=int,default=720571)
    p.add_argument("--times",type=int,default=128)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as tmp:
        b=a.binary.resolve() if a.binary else Path(tmp)/"quartets"
        if not a.binary:
            compile_binary(b)
        audit(b,a.seed,a.times)
        rejected(b)
