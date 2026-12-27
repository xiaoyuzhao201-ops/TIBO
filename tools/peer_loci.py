"""Re-score a fitted backbone on the registered-material intersection of each study.

Retain all external observations from that study. Unmatched ingroup labels
are suppressed, never treated as an exterior. A collapsed sister position
is available for context only and cannot veto the original edge.
"""
import argparse
from collections import Counter
from hashlib import sha256
from math import prod
import mmap
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from position_panel import BASE,ROSTER,SOURCE,REF,Index,join,rows,content,tsv,dump,check_file,ensure
from restrict_loci import restrict
from score_panels import RECORD,writer,PRODUCTS,PANELS,path,summary,compare,PAIR
from tibo.systematics.panels import majority
from replay_regraft import REGRAFT


def select(t,index):
    peer,samples,anchors,order,branches,projection,terms=index
    edges=[]
    for r in branches:
        if not r["tip"] and r["parent"]:
            node=r["node"]
            parent=branches[r["parent"]-1]["node"]
            # Both child sides survive by definition of a projected bifurcation.
            # The original sister survives exactly when the immediate parent survives.
            direct=int(t.parent[node]==parent)
            edges.append(dict(node=node,edge=r["edge"],parent=parent,direct=direct))
    ensure(len(edges)==len(anchors)-2,"incomplete projected topology")
    return edges


def recode(panel,index,query):
    peer,samples,anchors,order,branches,projection,terms=index
    folder=path(panel)
    _,ref,n,ext,nloci=PANELS[panel]
    m=len(anchors)
    labels={i:order[anchors[k]] for i,k in enumerate(samples,1) if k in anchors}
    labels.update({n+i:m+i for i in range(1,ext+1)})
    ensure(n==len(samples) and set(labels.values())==set(range(1,m+ext+1)),"invalid intersection")
    observed=[]
    with query.open("w",encoding="ascii") as f:
        print(m+ext,len(branches),file=f)
        for b in branches:
            print(b["parent"],b["tip"],file=f)
        for (key,tree),r in zip(content(folder/"topologies.tsv.gz","locus\ttree"),rows(folder/"manifest.tsv"),strict=True):
            ensure(key==r["locus"] and tree.count(",")+1==int(r["tips"]),"inconsistent source tree")
            selected=restrict(tree,labels)
            tips=selected.count(",")+1
            observed.append(dict(locus=key,tips=tips,reference=tips-int(r["external"]),
                                 external=r["external"],sha256=sha256(selected.encode("ascii")).hexdigest()))
            print(key,selected,file=f)
    ensure(len(observed)==nloci,"truncated gene list")
    return observed


def robust_alternative(values):
    """At most one resolved pairing can have an equal-locus majority."""
    useful=[v for v in values if prod(v[:4])]
    conditions=[]
    for j,tag in enumerate(("ab","ac","bc"),4):
        data=[r[:4]+r[j:7]+r[4:j]+r[7:] for r in useful]
        if majority(data,omit=True)==1:
            conditions.append(tag)
    ensure(len(conditions)<=1,"contradictory majorities")
    return "".join(conditions)


def score_panel(panel,base,t,index,binary,tmp,dest,full_check=False,roster=ROSTER):
    folder=path(panel)
    query=tmp/"query"
    cells=tmp/"cells"
    edges=select(t,index)
    manifest=recode(panel,index,query)
    print(panel,"intersection",len(edges)+2,"direct edges",sum(r["direct"] for r in edges),
          "loci",len(manifest),"minimum projected labels",min(r["tips"] for r in manifest),flush=True)
    with query.open("rb") as f,cells.open("wb") as out:
        subprocess.run([binary,*(["--compare"] if full_check else [])],stdin=f,stdout=out,check=True)
    dest.mkdir()
    (dest/"manifest.tsv").write_text(tsv(manifest))
    stride=len(edges)*RECORD.size
    ensure(cells.stat().st_size==len(manifest)*stride,"incomplete panel")
    verdicts=Counter()
    direct=Counter()
    with cells.open("rb") as file,mmap.mmap(file.fileno(),0,access=mmap.ACCESS_READ) as data, \
              writer(dest/PRODUCTS[0]) as evidence,writer(dest/PRODUCTS[1]) as detail:
        detail.writerow(["node","ordered_counts"])
        for i,r in enumerate(edges):
            key=r["node"]
            units=[RECORD.unpack_from(data,j) for j in range(i*RECORD.size,len(data),stride)]
            result=summary(key,units)
            vote=robust_alternative(units)
            ensure((vote=="ab")==bool(result["strict_after_any_one"]),"inconsistent robust majority")
            result={**r,"robust":vote,**result}
            tag=vote or ("undecided" if result["decisive"] else "missing")
            verdicts[tag]+=1
            if r["direct"]:
                direct[tag]+=1
            if not i:
                evidence.writerow(result.keys())
            evidence.writerow(result.values())
            detail.writerow([key,";".join(",".join(map(str,unit)) for unit in units)])
    report=dict(method="same-material-quartets-1",base=check_file(base),materials=check_file(roster),
        source=check_file(folder/"topologies.tsv.gz"),input=check_file(query),panel=panel,
        reference=REF[panel],shared=len(edges)+2,genes=len(manifest),projected=len(edges),
        direct=sum(direct.values()),all_robust=dict(sorted(verdicts.items())),direct_robust=dict(sorted(direct.items())))
    (dest/"summary.json").write_text(dump(report))
    print(panel,"same sides",dict(direct),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--roster",type=Path,default=ROSTER)
    p.add_argument("--base",type=Path,default=REGRAFT/"scores/candidate.tsv.gz")
    p.add_argument("--panel",choices=SOURCE,action="append")
    p.add_argument("--binary",type=Path)
    p.add_argument("--dense-check",action="store_true")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=REGRAFT/"peers")
    a=p.parse_args()
    t=Index(rows(a.base))
    panels=a.panel or list(SOURCE)
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=a.binary.resolve() if a.binary else tmp/"polytomy"
        if not a.binary:
            subprocess.run(["c++","-O3","-std=c++17","-Wall","-Wextra",str(HERE/"polytomy.cpp"),"-o",exe],check=True)
        target=a.output or tmp
        target.mkdir(exist_ok=True)
        for ref in dict.fromkeys(REF[k] for k in panels):
            index=join(t,ref,a.roster)
            for k in panels:
                if REF[k]!=ref:
                    continue
                dest=target/k
                score_panel(k,a.base,t,index,exe,tmp,dest,a.dense_check,a.roster)
                if not a.output:
                    for f in sorted(dest.iterdir()):
                        ensure(check_file(f)==check_file(a.verify/k/f.name),"different counts "+k+" "+f.name)
        for cut,raw in PAIR.items():
            if cut in panels and raw in panels:
                compare(target/raw,target/cut)


if __name__=="__main__":
    main()
