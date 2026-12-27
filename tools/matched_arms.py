"""Compare the same four arms, on the same locus and same registered tips.

The four arms are defined once by a specified candidate tree. We compare
the two marginal counts, not a cellwise cross-tabulation of all quartets.
"""
from collections import Counter
from hashlib import sha256
from math import prod,fsum
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import mmap
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from peer_loci import select,RECORD,writer,join,robust_alternative,restrict,content,summary
from tibo.systematics import DATA,rows,ensure,dump,tsv,check_file
from tibo.systematics.tree import Index
from tibo.systematics.panels import path
from tibo.systematics.extent import _write

K=DATA/"loci/topologies.tsv.gz"
Z=path("z24")/"topologies.tsv.gz"
NUMBER=re.compile("[0-9]+")
SIDES=("kew4","nuclear")


def align(index,pair):
    _,samples,anchors,order,branches,*_=index
    ks=Index(rows(DATA/"kew4/kew4.tsv.gz")).tips
    left={i:order[s] for i,s in enumerate(ks,1) if s in order}
    right={i:order[anchors[s]] for i,s in enumerate(samples,1) if s in anchors}
    complete=set(range(1,len(order)+1))
    ensure(set(left.values())==set(right.values())==complete,"sample mapping is not onto")
    with pair[0].open("w",encoding="ascii") as a,pair[1].open("w",encoding="ascii") as b:
        for f in (a,b):
            print(len(anchors),len(branches),file=f)
            for p in branches:
                print(p["parent"],p["tip"],file=f)
        for (key,u),(name,v) in zip(content(K,"locus\ttree"),content(Z,"locus\ttree"),strict=True):
            ensure(key==name,"locus not paired")
            def mapped(t,m):
                return {m[i] for i in map(int,NUMBER.findall(t)) if i in m}
            shared=mapped(u,left)&mapped(v,right)
            ensure(len(shared)>=4,"insufficient paired terminals")
            trace=[]
            for t,m,f in ((u,left,a),(v,right,b)):
                small=restrict(t,{k:y for k,y in m.items() if y in shared})
                ensure(set(map(int,NUMBER.findall(small)))==shared,"counterpart lost")
                print(key,small,file=f)
                trace.append(sha256(small.encode("ascii")).hexdigest())
            yield dict(locus=key,shared=len(shared),kew4=trace[0],nuclear=trace[1])


def analyze(edge,cells):
    l,r=cells
    ensure(all(x[:4]==y[:4] for x,y in zip(l,r,strict=True)),"different arms")
    ensure(all(not x[7] for x in l),"unexpected unresolved Kew quartet")
    table=dict(edge)
    observed=[(x,y) for x,y in zip(l,r,strict=True) if prod(x[:4])]
    table.update(decisive=len(observed),identical_counts=sum(x==y for x,y in observed),
                 occurrences=sum(prod(x[:4]) for x,y in observed))
    for name,values in zip(SIDES,cells,strict=True):
        base=summary(edge["node"],values)
        table[name]=robust_alternative(values)
        ensure(bool(base["strict_after_any_one"])==(table[name]=="ab"),"marginal decision changed")
        for field in ("ab","ac","bc","other","only_unresolved","partly_unresolved","any_resolved",
                "q_ab","q_ac","q_bc","q_u","min_without_one","max_without_one","pooled_q_ab",
                "quartets_ab","quartets_ac","quartets_bc","quartets_u","gcf"):
            table[name+"_"+field]=base[field]
    if observed:
        # Lower bound on discordant cells of paired quartets at each locus.
        delta=[sum(abs(h-k) for h,k in zip(x[4:],y[4:]))//2 for x,y in observed]
        table["minimum_different"]=sum(delta)
        table["mean_minimum_rate"]=format(fsum(n/prod(x[:4]) for n,(x,y) in zip(delta,observed))/len(observed),".15g")
    else:
        table["minimum_different"]=0
        table["mean_minimum_rate"]=""
    return table


def run(base,roster,dest,tmp,exe):
    t=Index(rows(base))
    index=join(t,"nuclear",roster)
    edges=select(t,index)
    queries=[tmp/(k+"-input") for k in SIDES]
    outputs=[tmp/(k+"-cells") for k in SIDES]
    manifest=list(align(index,queries))
    ensure(len(manifest)==353,"incomplete gene register")
    print("cases",len(edges),"genes",len(manifest),flush=True)
    stride=len(edges)*RECORD.size
    for source,out in zip(queries,outputs,strict=True):
        with source.open("rb") as inp,out.open("wb") as stream:
            subprocess.run([exe],stdin=inp,stdout=stream,check=True)
        ensure(out.stat().st_size==len(manifest)*stride,"truncated count data")
        print(out.name,"counted",flush=True)
    dest.mkdir(parents=True)
    (dest/"manifest.tsv").write_text(tsv(manifest))
    totals=[]
    with outputs[0].open("rb") as f, outputs[1].open("rb") as g, \
            mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as one, \
            mmap.mmap(g.fileno(),0,access=mmap.ACCESS_READ) as two, \
            writer(dest/"cells.tsv.gz") as sink:
        sink.writerow(["node","ordered_counts"])
        for i,r in enumerate(edges):
            cells=[[RECORD.unpack_from(z,j) for j in range(i*RECORD.size,len(z),stride)] for z in (one,two)]
            totals.append(analyze(r,cells))
            sink.writerow([r["node"],";".join(",".join(map(str,x[:7]+y[4:])) for x,y in zip(*cells,strict=True))])
    _write(dest/"summary.tsv.gz",tsv(totals))
    def verdict(x):
        return x or "undecided"
    stats=Counter(verdict(r["kew4"])+"_"+verdict(r["nuclear"]) for r in totals if r["direct"])
    report=dict(method="paired-arm-marginals-1",tree=check_file(base),roster=check_file(roster),
                kew4=check_file(K),nuclear=check_file(Z),inputs=[check_file(p) for p in queries],
                genes=len(manifest),tips=len(index[2]),groups=len(edges),
                direct=sum(stats.values()),outcomes=dict(sorted(stats.items())))
    (dest/"summary.json").write_text(dump(report))
    print(report,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roster",type=Path,default=DATA/"registrations/expanded/extent/roster.tsv.gz")
    p.add_argument("--base",type=Path,default=DATA/"inference/scores/candidate.tsv.gz")
    p.add_argument("--verify",type=Path,default=DATA/"agreements/g10/matched")
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/"score"
        subprocess.run(["c++","-O3","-std=c++17","-Wall","-Wextra",HERE/"polytomy.cpp","-o",exe],check=True)
        dest=args.output or tmp/"compare"
        run(args.base,args.roster,dest,tmp,exe)
        if not args.output:
            hashes=lambda folder:{p.name:check_file(p) for p in folder.iterdir()}
            ensure(hashes(dest)==hashes(args.verify),"unexpected paired count")
            print("verified")
