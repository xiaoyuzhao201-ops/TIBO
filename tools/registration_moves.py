"""Trace three strict G12 witnesses through the source-specific Z24 placement fit."""
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import groupby,combinations
from collections import Counter
import argparse
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from free_ports import initial,projection,restrict,compile_program,moved,totals,path,content,PANELS
from tibo.systematics import rows,DATA,tsv,ensure,check_file
from tibo.systematics.tree import Index
from tibo.systematics.insertion import register
from tibo.systematics.extent import _write

ROOT=DATA/"jointfit/g10/comparison"
SOURCE=DATA/"mobile/g10/z24"


def witnesses(folder=ROOT):
    ids={r["id"] for r in rows(folder/"comparisons.tsv.gz")
         if "strict" in r["previous"].split(",") and r["result"]=="refuted"}
    units=register()[0]
    result={}
    n=Counter()
    for r in rows(folder/"witnesses.tsv.gz"):
        k=r["id"]
        if k not in ids:
            continue
        ensure(r["study"]=="z24","new study")
        tips=tuple(units[r[c]]["nuclear"] for c in ("inside","intruder","other"))
        ensure(all(tips) and result.setdefault(k,tips)==tips,"different case witnesses")
        n[k]+=1
    ensure(len(ids)==len(result)==3 and all(v==4 for v in n.values()),"different strict counterexamples")
    return result


def resolution(a,b,c):
    """For three root-to-tip paths compare lengths of all common prefixes."""
    order=(a,b,c)
    result=[]
    for i,j in combinations(range(3),2):
        x,y=order[i],order[j]
        result.append(len(set(x)&set(y)))
    return ("xy","xz","yz")[result.index(max(result))] if max(result)>min(result) else "u"


def trace(dest,exe):
    triples=witnesses()
    anchors={x for row in triples.values() for x in row}
    positions=DATA/"positions/g10"
    data=DATA/"ports/g10/z24/tree.tsv.gz"
    reg=list(rows(positions/"nuclear-registry.tsv"))
    by_name={r["sample"]:int(r["entry"]) for r in reg}
    names={v:k for k,v in by_name.items()}
    _,study,n,external,count=PANELS["z24"]
    loci=list(content(path("z24")/"topologies.tsv.gz","locus\ttree"))
    ensure(len(loci)==count==353,"different sampling")
    t=initial(Index(rows(data)),by_name,n)
    base=projection(positions,study,reg)
    records=[]
    evidence=[]
    moves=[]
    scores={(int(r["step"]),r["locus"]):r for r in rows(SOURCE/"scores.tsv.gz")}
    def record(step,model):
        def route(s):
            v=by_name[s]
            path=[v]
            while v!=t.root:
                v=t.parent[v]
                path.append(v)
            return path
        targets=restrict(t,base)
        for k,group in triples.items():
            a,b,c=group
            records.append(dict(id=k,step=step,model=model,x=a,y=b,z=c,
                    shape=resolution(*(route(s) for s in group)),
                    **{letter:targets[by_name[s]] for letter,s in zip(("x_port","y_port","z_port"),group)}))
    for step,items in groupby(rows(SOURCE/"paths.tsv.gz"),key=lambda r:int(r["step"])):
        record(step,"initial" if step==0 else "relaxed")
        chosen=[{k:int(r[k]) for k in ("tip","original","best_edge","gain","edge")}
                for r in items if r["move"]=="1"]
        relevant=[r for r in chosen if names[r["tip"]] in anchors]
        if relevant:
            scores0=totals(t,n+external,loci,exe)
            ensure(all(int(scores[step,r["locus"]]["agree"])==r["agree"] for r in scores0),
                   "original count changed")
        for r in relevant:
            name=names[r["tip"]]
            ensure(t.pre[r["original"]-1]==t.parent[r["tip"]],"wrong pre-move edge")
            other=moved(t,[r])
            scores1=totals(other,n+external,loci,exe)
            diff=[]
            for i,(a,b) in enumerate(zip(scores0,scores1,strict=True)):
                ensure(a["locus"]==b["locus"] and a["opportunities"]==b["opportunities"]
                       and a["unresolved"]==b["unresolved"],"different locus or missingness")
                delta=b["agree"]-a["agree"]
                diff.append(delta)
                evidence.append(dict(sample=name,step=step,index=i,locus=a["locus"],pre=a["agree"],
                                     post=b["agree"],change=delta))
            ensure(sum(diff)==r["gain"],"single-tip gain does not equal archived move")
            summary=dict(sample=name,step=step,before=r["edge"],after=restrict(other,base)[r["tip"]],
                         improvement=sum(diff),even=sum(diff[::2]),odd=sum(diff[1::2]),
                         minimum=sum(diff)-max(diff),maximum=sum(diff)-min(diff),
                         positive=sum(x>0 for x in diff),negative=sum(x<0 for x in diff),zero=diff.count(0))
            moves.append(summary)
            print(summary,flush=True)
        if chosen:
            t=moved(t,chosen)
    ensure(t.newick()+"\n"==(SOURCE/"solution.nwk").read_text(),"final tree mismatch")
    dest.mkdir(parents=True)
    (dest/"moves.tsv").write_text(tsv(moves))
    (dest/"steps.tsv").write_text(tsv(records))
    _write(dest/"gains.tsv.gz",tsv(evidence))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"registrations/moves")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        exe=Path(d)/"score"
        compile_program("poly_agreement",exe)
        out=a.output or Path(d)/"rerun"
        trace(out,exe)
        if not a.output:
            sums=lambda folder:{p.name:check_file(p) for p in folder.iterdir()}
            ensure(sums(out)==sums(a.verify),"movement counts changed")
            print("verified")
