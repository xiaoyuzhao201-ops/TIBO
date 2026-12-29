"""G54. Identify exactly which zone-wise single-reference changes need follow-up."""
import argparse
import subprocess
from collections import defaultdict,Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import COUNTS as G40,walk
from .boundary_input import Design,ROOT,STUDY,SOURCES
from .boundary_scores import read_profiles
from .early_decisions import source
from .systematics import dump,ensure,rows,tsv

VERSION="g20261227.54"
HOME=STUDY/"g54"
BOUNDS=HOME/"bounds"
ARMS={"O":("A","C","D"),"I":("L","R","C")}
SYMBOLS={"A":"A","B":"B","C":"C","0":"missing","1":"single","M":"mixed"}


def compile_worker(exe):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",str(ROOT/"tools/reference_envelope.cpp"),"-o",str(exe)],check=True)


def exchange(job,raw,width,loci,q):
    ensure(width>0 and q in ARMS and len(raw)==width*loci*40,"incomplete envelope tape")
    job.stdin.write(f"{width} {loci} {int(q=='I')}\n".encode()+raw)
    job.stdin.flush()
    for _ in range(width):
        data=job.stdout.readline().decode().split()
        ensure(len(data)==8,"missing envelope")
        yield int(data[0]),int(data[1]),[(int(data[i]),data[i+1]) for i in (2,4,6)]


def compute(directory):
    ledger={(r["node"],r["panel"],r["question"]):r for r in rows(source(G40,"ledger.tsv.gz"))}
    d=Design()
    original={(n,p,q,u):(int(total),int(a),(v,x,y)) for n,p,q,u,rec,tip,total,v,a,x,b,y in read_profiles()}
    stats=defaultdict(Counter)
    results=[]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"limits"
        compile_worker(exe)
        with subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as job:
            for p,(study,_) in SOURCES.items():
                for r,samples,genes,data in walk(directory,d,p,ledger):
                    n,q=r["node"],r["question"]
                    ledger.pop((n,p,q))
                    if not samples: continue
                    l,r_,c=map(len,d.arms(n,p))
                    sizes={"L":l,"R":r_,"A":l+r_,"C":c,"D":len(d.registered[study])-l-r_-c}
                    for u,(count,e,limits) in zip(samples,exchange(job,data,len(samples),len(genes),q),strict=True):
                        old,even,votes=original.pop((n,p,q,u))
                        ensure((count,e)==(old,even),"changed reference coverage")
                        for j,(singles,letters) in enumerate(limits):
                            arm=ARMS[q][j]
                            ensure(0<=singles<=count and all(ch=="?" or SYMBOLS[ch]==v for ch,v in zip(letters,votes,strict=True)),"certificate violates original")
                            tally=stats[p,q,arm]
                            t=sizes[arm]
                            tally["profiles"]+=1
                            tally["anchors"]+=t
                            tally["sole_rows"]+=singles
                            if "?" in letters:
                                tally["ambiguous"]+=1
                                tally["expand"]+=t
                                tally["cells"]+=t*count
                            elif singles:
                                tally["single_only"]+=1
                                tally["sole_cap"]+=min(t,singles)
                            else: tally["fixed"]+=1
                        results.append(dict(panel=p,node=n,unit=u,question=q,**{
                            f"zone{j}_single":s for j,(s,v) in enumerate(limits)},**{
                            f"zone{j}_bound":v for j,(s,v) in enumerate(limits)}))
                print(p,len(results),flush=True)
            job.stdin.close()
            ensure(not job.stdout.read(1) and job.wait()==0,"worker terminated")
    ensure(not ledger and not original,"incomplete envelope")
    for p in SOURCES:
        for q,zones in ARMS.items():
            sizes={stats[p,q,z]["profiles"] for z in zones}
            ensure(len(sizes)==1 and 0 not in sizes,"nonuniform reference zones")
    summary=[dict(panel=p,question=q,zone=z,**{k:v[k] for k in "profiles anchors sole_rows ambiguous expand cells single_only sole_cap fixed".split()}) for (p,q,z),v in stats.items()]
    return {"envelopes":results,"summary.tsv":tsv(summary),
            "summary.json":dump(dict(version=VERSION,rows=len(results),scale=1<<28))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(deliver(a.out or BOUNDS,compute(a.cells),a.out is None))
