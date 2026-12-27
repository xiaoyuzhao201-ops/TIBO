"""Enumerate placements on small trees and score every eligible quartet directly."""
import argparse
import csv
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check_polytomy import newick,shuffled,edge_paths,check
from check_poly_agreement import classify
from position_panel import refine

FIELDS=("optima","even","odd","normalized_bound","union","intersection")


def unpack(s):
    out=set()
    if s:
        for item in s.split(","):
            v=list(map(int,item.split("-")))
            out.update(range(v[0],v[-1]+1))
    return out


def reference(tree,bound,ext):
    parts=[]
    def add(t,p):
        i=len(parts)+1
        parts.append((p,t if isinstance(t,int) else 0))
        if isinstance(t,tuple):
            for k in t:
                add(k,i)
    add(tree,0)
    return f"{bound} {len(parts)}\n"+"".join(f"{p} {t}\n" for p,t in parts)+str(ext)+"\n"


def placements(tree,external,query):
    def possibilities(t):
        yield (query,t)
        if isinstance(t,tuple):
            x,y=t
            for a in possibilities(x):
                yield (a,y)
            for b in possibilities(y):
                yield (x,b)
    for p in possibilities(tree):
        yield edge_paths((p,*external))


def verify(binary,rng,times,restricted=None):
    positions=queries=checks=ties=invalids=0
    for _ in range(times):
        n=rng.randint(2,9)
        ext=rng.randint(0,4)
        nr=rng.randint(1,4)
        bound=n+ext+nr
        if bound<4:
            bound+=1
            nr+=1
        exterior=list(range(n+1,n+ext+1))
        keys=list(range(1,n+1))
        t=shuffled(rng,keys,True)
        labels=iter(keys)
        def number(v):
            return next(labels) if type(v)==int else tuple(map(number,v))
        t=number(t)
        count=rng.randint(1,12)
        genes=[shuffled(rng,rng.sample(range(1,bound+1),rng.randint(3,bound)),False) for _ in range(count)]
        data=reference(t,bound,ext)+"".join(f"{i+1} {newick(g)};\n" for i,g in enumerate(genes))
        with TemporaryDirectory() as tmp:
            extra=Path(tmp)/"fractions.tsv"
            raw=subprocess.check_output([binary,"--full","--records",extra],input=data.encode()).decode().splitlines()
            evidence=list(csv.DictReader(extra.read_text().splitlines(),delimiter="\t"))
        detail={}
        m=nr*(2*n-1)
        for line in raw[:m]:
            j,k,x,z=map(int,line.split())
            detail[j,k]=(x,z)
        result=list(csv.DictReader(raw[m:],delimiter="\t"))
        if restricted:
            wanted=[j for j in range(nr,0,-1) if j%2 or nr<3]
            with TemporaryDirectory() as work:
                keys_path=Path(work)/"queries"
                keys_path.write_text(" ".join(map(str,wanted)))
                selected=subprocess.check_output([restricted,keys_path],input=data.encode()).decode().splitlines()
                for selected_line,j in zip(selected,wanted,strict=True):
                    col,den,*values=map(int,selected_line.split())
                    check(col==j and den==int(result[j-1]["trials"]) and
                          values==[detail[j,k][0] for k in range(1,2*n)],"query-filtered profile differs")
        check(len(result)==nr and len(detail)==m,"wrong output size")
        def maxima(profile):
            top=max(profile)
            return {i for i,v in enumerate(profile,1) if v==top}
        for j,r in enumerate(result,1):
            x=n+ext+j
            queries+=1
            samples=list(placements(t,exterior,x))
            sites=list(range(1,len(samples)+1))
            present=valid=distinct=trials=0
            scores=[]
            denominators=[]
            for g in genes:
                truth=edge_paths(g)
                if x in truth:
                    present+=1
                tests=[comb for comb in combinations(sorted(set(keys+exterior)&truth.keys()),3)
                       if x in truth and comb[1]<=n]
                expected=[classify(truth,(*tr,x)) for tr in tests]
                absolute=[sum(classify(p,(*tr,x))==e for tr,e in zip(tests,expected)) for p in samples]
                checks+=len(tests)*len(samples)
                scores.append([k-absolute[0] for k in absolute])
                distinct+=len(set(absolute))>1
                valid+=bool(tests)
                trials+=len(tests)
                denominators.append(len(tests))
            full=list(map(sum,zip(*scores)))
            win=maxima(full)
            normalized=[sum(Fraction(v,d) for v,d in zip(c,denominators) if d) for c in zip(*scores)]
            floor=[sum((v<<26)//d for v,d in zip(c,denominators) if d) for c in zip(*scores)]
            for i in sites:
                check(detail[j,i]==(full[i-1],floor[i-1]),f"query {j} edge {i} differs in {data}")
            loo=[maxima([a-b for a,b in zip(full,values)]) for values,d in zip(scores,denominators) if d]
            sets=[win,maxima([sum(c[::2]) for c in zip(*scores)]),maxima([sum(c[1::2]) for c in zip(*scores)]),
                  {i for i in sites if floor[i-1]+max(1,valid)>max(floor)},set().union(*loo),
                  set.intersection(*loo) if loo else set()]
            for field,correct in zip(FIELDS,sets,strict=True):
                check(unpack(r[field])==correct,f"wrong {field} {r} != {correct}")
            optimal,changed=refine(r,[x for x in evidence if int(x["query"])==j])
            check(optimal==maxima(normalized),"failed exact normalization")
            observed=[k for k,d in enumerate(denominators,1) if d]
            check(changed=={k:a for k,a in zip(observed,loo) if a!=win},"wrong omission list")
            check(maxima(normalized)<=sets[3],"rounded interval missed the equal-gene optimum")
            gap=sorted(set(full),reverse=True)
            check(r["gap"]==("" if len(gap)==1 else str(gap[0]-gap[1])),"wrong runner-up")
            expectation=dict(query=j,present=present,valid=valid,varying=distinct,trials=trials,best=max(full),
                             changed=sum(a!=win for a in loo),disjoint=sum(not a&win for a in loo))
            check(all(int(r[k])==v for k,v in expectation.items()),f"incorrect summary {r} vs {expectation}")
            positions+=len(sites)
            ties+=len(win)>1
            invalids+=valid==0
    print("cases",times,"queries",queries,"edges",positions,"quartets",checks,"ties",ties,"uncovered",invalids)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--times",type=int,default=400)
    p.add_argument("--seed",type=int,default=221176)
    p.add_argument("--compromise",action="store_true",help="also recheck score vectors with selected columns")
    a=p.parse_args()
    with TemporaryDirectory() as td:
        binary=a.binary.resolve() if a.binary else Path(td)/"check"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"insert_panel.cpp"),"-o",binary],check=True)
        test=None
        if a.compromise:
            test=Path(td)/"score"
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",HERE/"compromise_scores.cpp","-o",test],check=True)
        verify(binary,Random(a.seed),a.times,test)
