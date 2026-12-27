"""Audit one inherited NN interchange by study. Never use traits to choose an edge."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from joint_kernel import topology,convert,CASES
from tibo.locus_science import content
from tibo.systematics import DATA,ensure,rows,tsv,check_file
from tibo.systematics.insertion import register
from tibo.systematics.panels import PANELS,summary,DETAIL
from tibo.systematics.flank import quartets

BRANCH="i10-n00205"
SAMPLE="k4-s00100"
PANELS0={"kew4":("loci","kew4",20475,10,353),**PANELS}


def colours(t,x):
    v=t.parent[t.leaf[x]]
    s=t.parent[v]
    ensure(v and s and s!=t.root,"cannot identify all four neighbourhoods")
    return {u:0 if u==x else 1 if t.bounds[v][0]<=t.position[u]<=t.bounds[v][1] else
            2 if t.bounds[s][0]<=t.position[u]<=t.bounds[s][1] else 3 for u in t.tips}


def assign(fits):
    units,_=register()
    names=dict(enumerate(sorted(units),1))
    anchors={r["kew4"]:u for u,r in units.items() if r["kew4"]}
    out=None
    for key in CASES:
        t=convert(topology(fits/key/"solution.nwk",len(names)+1,len(names)+1),names)
        label=colours(t,anchors[SAMPLE])
        ensure(out is None or out==label,"different four-way partition")
        out=label
    from tibo.systematics.tree import Index
    g=Index(rows(DATA/"inference/scores/candidate.tsv.gz"))
    ensure(g.parent[g.leaf[SAMPLE]]==BRANCH and
           all(out[anchors[k]]==i for k,i in colours(g,SAMPLE).items()),"anchor partition changed")
    ensure([sum(i==j for i in out.values()) for j in range(3)]==[1,17,12],"unexpected flank sizes")
    return units,out


def ids_by_study(ref,units):
    if ref=="kew4":
        return {int(v[4:]):u for u,r in units.items() if (v:=r["kew4"])}
    return {int(r["entry"]):r["unit"] for r in rows(DATA/"positions/g10"/(ref+"-registry.tsv"))}


def views(names,n,ex,units,labels):
    ensure(set(names)==set(range(1,n+1)),"nonconsecutive tip numbers")
    all_ids={i:labels[u] for i,u in names.items()}
    all_ids.update({n+i+1:3 for i in range(ex)})
    anchored={i:j for i,j in all_ids.items() if i>n or units[names[i]]["kew4"]}
    return {"full":all_ids,"anchors":anchored}


def compute(folder,output):
    units,colours0=assign(folder)
    members=[dict(unit=k,flank="ABC"[v],**{j:units[k][j] for j in ("kew4","nuclear","chen","onekp")})
             for k,v in sorted(colours0.items(),key=lambda p:(p[1],p[0])) if v<3]
    (output/"sides.tsv").write_text(tsv(members))
    details=[]
    totals=[]
    for study,(dirname,ref,n,ex,count) in PANELS0.items():
        folder=DATA/dirname
        names=ids_by_study(ref,units)
        subsets=views(names,n,ex,units,colours0)
        scores=defaultdict(list)
        for (locus,tree),r in zip(content(folder/"topologies.tsv.gz","locus\ttree"),rows(folder/"manifest.tsv"),strict=True):
            ensure(r["locus"]==locus,"unmatched gene")
            cache={}
            for mode,labels in subsets.items():
                if len(labels) not in cache:
                    cache[len(labels)]=quartets(tree,labels)
                q=cache[len(labels)]
                scores[mode].append(q)
                details.append(dict(study=study,view=mode,locus=locus,**dict(zip(DETAIL,q,strict=True))))
        for mode,cells in scores.items():
            ensure(len(cells)==count,"gene count mismatch")
            if study=="kew4":
                baseline=next(r["ordered_counts"] for r in rows(DATA/"inference/scores/quartets.tsv.gz") if r["node"]==BRANCH)
                ensure(cells==[tuple(map(int,c.split(",")))+(0,) for c in baseline.split(";")],"Kew cell mismatch")
            report=summary(BRANCH,cells)
            report.pop("states")
            ns=list(subsets[mode].values())
            winner=",".join(k for k in ("ab","ac","bc") if report["quartets_"+k]>0 and
                           report["quartets_"+k]==max(report["quartets_"+j] for j in ("ab","ac","bc")))
            totals.append(dict(study=study,view=mode,**dict(zip("abcd",map(ns.count,range(4)),strict=True)),pooled_best=winner,**report))
            print(study,mode,report["decisive"],*[report["q_"+j][:6] for j in ("ab","ac","bc","u")],
                  "pooled",winner,flush=True)
    (output/"counts.tsv").write_text(tsv(details))
    (output/"support.tsv").write_text(tsv(totals))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--fits",type=Path,default=DATA/"jointfit/g10/fits")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"diagnoses/stratiotes")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)
        dest.mkdir(exist_ok=True,parents=True)
        compute(a.fits,dest)
        if not a.output:
            for f in dest.iterdir():
                ensure(check_file(f)==check_file(a.verify/f.name),"changed "+f.name)
            print("verified")
