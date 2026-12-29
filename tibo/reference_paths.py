"""G54. Re-evaluate conditionally variable roles using actual endpoint path counts."""
import argparse
import gzip
import subprocess
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import walk
from .boundary_scores import read_profiles,checked_ledger,classify
from .early_decisions import source
from .published_panels import numerical,PANELS
from .reference_envelope import BOUNDS,SYMBOLS,HOME,ROOT,SOURCES,Design
from .systematics import ensure,rows,tsv

COUNTS=HOME/"scores"
KEYS="anchor panel node unit question n vote n0 half0 n1 half1".split()
ROLES={"O":("A","C","D"),"I":("C","L","R")}
ORDER={"O":(0,1,2),"I":(2,0,1)}
NONE=(0,"missing",0,"missing",0,"missing")


def compile_worker(exe):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",str(ROOT/"tools/reference_paths.cpp"),"-o",str(exe)],check=True)


def write(job,*items):
    job.stdin.write((" ".join(map(str,items))+"\n").encode())


def attach(job,trees,p,d):
    study,limit=SOURCES[p]
    refs=sorted(d.registered[study].values())
    write(job,limit,PANELS[p]["loci"])
    write(job,len(refs),*refs)
    markers=[]
    for gene,raw in numerical(trees,p):
        markers.append(gene)
        job.stdin.write(raw+b"\n")
    return tuple(markers),refs


def response(line):
    fields=line.split()
    ensure(len(fields)>=3 and len(fields[2])==3,"truncated path response")
    n,n0=int(fields[0]),int(fields[1])
    code=fields[2]
    if "?" in code:
        data=list(map(int,fields[3:]))
        entries=[tuple(data[i:i+5]) for i in range(0,len(data),5)]
        ensure(len(entries)==n and len(data)==5*n and all(e[1]>=sum(e[2:]) for e in entries),"bad exact input")
        grade=classify(entries)
        ensure(grade[::2]==(n,n0,n-n0) and all(c=="?" or SYMBOLS[c]==v for c,v in zip(code,grade[1::2],strict=True)),"integer fallback mismatch")
        return grade,True
    ensure(len(fields)==3,"extra worker input")
    x,y,z=(SYMBOLS[c] for c in code)
    return (n,x,n0,y,n-n0,z),False


def roles(d,p,n,q,refs):
    left,right,c=d.arms(n,p)
    if q=="I":return c,left,right
    a=left+right
    unwanted=set(a+c)
    return a,c,tuple(t for t in refs if t not in unwanted)


def run_block(job,d,p,n,q,samples,raw,refs,pred,original,ledger,all_grades):
    study=SOURCES[p][0]
    members=roles(d,p,n,q,refs)
    items=[]
    total=0
    for u,(m,t) in samples.items():
        est=next(pred)
        old=next(original)
        ensure((n,p,q,u,m,t)==old[:6] and (est["node"],est["panel"],est["question"],est["unit"])==old[:4],
               "different source order")
        mask=0
        requests={}
        for k,j in enumerate(ORDER[q]):
            singles=int(est[f"zone{j}_single"])
            bound=est[f"zone{j}_bound"]
            a=ledger[p,q,ROLES[q][k]]
            a["zones"]+=1
            size=len(members[k])
            a["pairs"]+=size
            if not singles and "?" not in bound:
                a["certified"]+=size
                continue
            ensure(size and old[6]>0,"unnecessary expansion")
            requests[k]=(singles,bound)
            if size==1:
                ensure(singles==old[6],"sole reference missed")
                a["entire_role"]+=1
            else:
                mask|=1<<k
                a["path"]+=size
                total+=size
        items.append((u,t,mask,old[6:],requests))
    if total:
        write(job,len(samples),int(q=="I"))
        for k,arm in enumerate(members):
            if q=="I" or k!=2: write(job,len(arm),*arm)
        for unit,tip,mask,old,requests in items: write(job,tip,mask)
        job.stdin.write(raw)
        job.stdin.flush()
    for u,t,mask,old,requests in items:
        for k,(singles,bound) in requests.items():
            a=ledger[p,q,ROLES[q][k]]
            removed=0
            for tip in members[k]:
                anchor=d.unit[d.tips[study][tip]]
                if mask&(1<<k):
                    new,exact=response(job.stdout.readline().decode())
                    a["exact"]+=int(exact)
                else:new=NONE
                ensure(all(x<=y for x,y in zip(new[::2],old[::2],strict=True)),"newly observed marker")
                removed+=old[0]-new[0]
                if new[0]==old[0]:
                    ensure(all(x=="?" or SYMBOLS[x]==y for x,y in zip(bound,new[1::2],strict=True)),
                           "violation of deletion bounds")
                row=(anchor,p,n,u,q,*new)
                all_grades.update(("\t".join(map(str,row))+"\n").encode())
                if new!=old:
                    a["changed"]+=1
                    a["different_n"]+=int(new[0]!=old[0])
                    a["different_decision"]+=int(new[1::2]!=old[1::2])
                    yield row
            ensure(removed==singles,"wrong single-reference loss")


def calculate(trees,cells):
    d=Design()
    expected=checked_ledger()
    pred=iter(rows(source(BOUNDS,"envelopes.tsv.gz")))
    original=iter(read_profiles())
    stats={(p,q,k):Counter() for p in SOURCES for q,arms in ROLES.items() for k in arms}
    hashes=[]
    result=[]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"reference"
        compile_worker(exe)
        for p in SOURCES:
            with subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as job:
                all_grades=sha256()
                try:
                    markers,refs=attach(job,trees,p,d)
                    for index,(r,samples,genes,raw) in enumerate(walk(cells,d,p,expected)):
                        n,q=r["node"],r["question"]
                        expected.pop((n,p,q))
                        ensure(markers==tuple(genes),"marker order changed")
                        if samples:
                            result.extend(run_block(job,d,p,n,q,samples,raw,refs,pred,original,stats,all_grades))
                        if index%1000==0: print(p,index,n,len(result),flush=True)
                finally:
                    job.stdin.close()
                ensure(not job.stdout.read(1) and job.wait()==0,"path calculation error")
                hashes.append(dict(panel=p,expanded_sha256=all_grades.hexdigest()))
                print(p,len(result),flush=True)
    ensure(not expected and next(original,None) is None and next(pred,None) is None,"incomplete census")
    summary=[]
    for (p,q,k),c in stats.items():
        ensure(c["pairs"]==c["certified"]+c["entire_role"]+c["path"],"coverage gap")
        summary.append(dict(panel=p,question=q,role=k,**{name:c[name] for name in "zones pairs certified entire_role path exact changed different_n different_decision".split()}))
    result.sort()
    ensure(all(x[:5]<y[:5] for x,y in zip(result,result[1:])),"ambiguous removal")
    changes="\t".join(KEYS)+"\n"+"".join("\t".join(map(str,x))+"\n" for x in result)
    return {"changes.tsv.gz":changes,"summary.tsv":tsv(summary),"checked.tsv":tsv(hashes)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path,required=True)
    p.add_argument("--cells",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    data=calculate(a.trees,a.cells)
    if a.out:
        print(deliver(a.out,data))
    else:
        for key,text in data.items():
            path=source(COUNTS,key)
            raw=path.read_bytes()
            if key.endswith(".gz"):
                raw=gzip.decompress(raw)
            ensure(raw==text.encode(),"different reference path result "+key)
            print(key,len(raw),sha256(raw).hexdigest())
