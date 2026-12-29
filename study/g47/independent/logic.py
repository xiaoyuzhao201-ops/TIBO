"""G47 cross-check. Change one marker, then solve that instance from the original global graph."""
import argparse
import gzip
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_input import Design,LAYERS,SOURCES
from tibo.boundary_scores import SCORES as OLD,FLAGS
from tibo.boundary_logic import Framework,requirements
from tibo.early_decisions import source
from tibo.marker_counts import marker_order
from tibo.marker_scores import SCORES
from tibo.systematics import ensure,rows,tsv


def summarize(frame,terms):
    res=frame.closure.solve(terms,True)
    remaining=frame.closure.clash(terms)
    raw=bytearray(b"?"*len(frame.id))
    for i in res.yes:
        raw[i]=43
    for i in res.no:
        raw[i]=45
    new=sha256()
    total=0
    for n,c in sorted(frame.nodes.items()):
        if c.ways==1 or any(raw[i]==63 for i in frame.indices[n]):
            continue
        lo,hi,count=frame.bounds(n,res)
        ensure(lo==hi and count==1,"not actually unique")
        name=frame.d.group(frame.d.core(n)|lo)
        new.update(f"{n}\t{name}\n".encode())
        total+=1
    return dict(requests=len(terms),conflicts=len(remaining),deferred=len(res.deferred),forced_in=len(res.yes),
                forced_out=len(res.no),open=raw.count(63),newly_unique=total,
                variables_sha256=sha256(raw).hexdigest(),new_sha256=new.hexdigest())


def run():
    d=Design()
    orig=requirements(source(OLD,"blocks.tsv.gz"))
    markers=[("g40",-1,"")]+[(s,i,g) for s,genes in marker_order().items() for i,g in enumerate(genes)]
    changed=defaultdict(set)
    for r in rows(source(SCORES,"blocks.tsv.gz")):
        l,node,b=r["layer"],r["node"],r["block"]
        old,now=int(r["before"]),int(r["after"])
        ensure(sum(x<<j for j,x in enumerate(orig[l][node,b]))==old,"old demand")
        for flag,sign in ((1,"in"),(2,"out")):
            if (old^now)&flag:
                changed[l,r["panel"],int(r["position"]),r["locus"]].add((node,b,sign))
    output=[]
    for layer in LAYERS:
        frame=Framework(d,layer)
        full=frame.demands(orig[layer])["split"]
        cache={}
        for panel,j,locus in markers:
            mark=frozenset((frame.id[n,b],s) for n,b,s in changed.pop((layer,panel,j,locus),()))
            if mark not in cache:
                cache[mark]=summarize(frame,full.symmetric_difference(mark))
                if len(cache)%80==0:
                    print(layer,len(cache),"distinct choices recomputed",flush=True)
            output.append(dict(layer=layer,panel=panel,position=j,locus=locus,**cache[mark]))
        print(layer,len(cache),len(markers),flush=True)
    ensure(not changed,"excess delta")
    return tsv(output)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    data=run().encode("ascii")
    if a.out:
        with a.out.open("xb") as f:
            f.write(gzip.compress(data,mtime=0))
    else:
        ensure(gzip.decompress((HERE/"solutions.tsv.gz").read_bytes())==data,"G47 independent replay mismatch")
    print(len(data),sha256(data).hexdigest())
