"""Archive relative quartet scores for all projected edges and overlapping supplemental units."""
import argparse
from array import array
from pathlib import Path
import subprocess,sys
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from position_panel import join,prepare,Index,rows,ensure,SOURCE,REF,DATA,check_file,dump
from extend_roster import files
from score_loci import writer
from tibo.systematics.insertion import unpack,packed


def gen(binary,root,pos,tree,tmp,panel,targets,extent=None):
    study=REF[panel]
    cross=join(tree,study,(extent or DATA/"extent")/"roster.tsv.gz")
    index=tmp/"input"
    reg=prepare(panel,DATA/SOURCE[panel],cross,index)
    selected={int(r["query"]):r["unit"] for r in reg if r["query"] and r["unit"] in targets}
    ensure(selected,"empty multi-study subset")
    wanted=tmp/"wanted"
    wanted.write_text(" ".join(map(str,selected))+"\n")
    got=tmp/"reduced"
    with index.open("rb") as f, got.open("wb") as out:
        subprocess.run([str(binary),str(wanted)],stdin=f,stdout=out,check=True)
    reference={int(r["query"]):r for r in rows(pos/(panel+".tsv"))}
    path=root/(panel+".tsv.gz")
    ensure([int(r["edge"]) for r in rows(pos/(study+"-positions.tsv.gz"))]==list(cross[5].values()),
           "wrong panel edge map")
    width=len(cross[4])
    with got.open("rt",encoding="ascii") as f,writer(path) as w:
        w.writerow("unit query start deltas".split())
        for line,(q,u) in zip(f,selected.items(),strict=True):
            number,trials,*scores=map(int,line.split())
            r=reference[q]
            best=max(scores)
            choices={i for i,v in enumerate(scores,1) if v==best}
            gap=best-max((x for x in scores if x<best),default=best)
            ensure(number==q and r["unit"]==u and len(scores)==width and scores[0]==0 and
                best==int(r["best"]) and trials==int(r["trials"]) and gap==int(r["gap"] or "0") and
                choices==unpack(r["optima"]),"pooled placement scores differ from stored record")
            for i in range(0,width,2048):
                w.writerow([u,q,i+1,",".join(str(s-best) for s in scores[i:i+2048])])
    print(panel,len(selected),width,"score entries",len(selected)*width,check_file(path)[:12],flush=True)
    return dict(panel=panel,study=study,units=len(selected),width=width,scores=check_file(path),
                mapping=check_file(pos/(study+"-positions.tsv.gz")),placements=check_file(pos/(panel+".tsv")),
                genes=check_file(DATA/SOURCE[panel]/"topologies.tsv.gz"))


def generate(series,archive,position,ext,dest,tmp,panels,extent=None):
    binary=tmp/"score"
    subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",HERE/"compromise_scores.cpp","-o",binary],check=True)
    for label,path,pos in files(archive,position,series):
        d=dest/label
        d.mkdir(parents=True)
        t=Index(rows(path))
        targets={r["unit"] for r in rows(ext/(label+"-choices.tsv.gz")) if "," in r["studies"]}
        results=[gen(binary,d,pos,t,tmp,panel,targets,extent) for panel in panels]
        (d/"manifest.json").write_text(dump(dict(anchor=check_file(path),units=len(targets),panels=results)))


def stored(d,panel):
    table={}
    for r in rows(d/(panel+".tsv.gz")):
        scores=table.setdefault(r["unit"],array("q"))
        ensure(int(r["start"])==len(scores)+1,"interrupted score stream")
        scores.extend(map(int,r["deltas"].split(",")))
    return table


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    p.add_argument("--panel",action="append",choices=tuple(SOURCE))
    for k in ("archive","positions","extensions","output","verify"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    with TemporaryDirectory() as td:
        tmp=Path(td)
        dest=a.output or tmp/"scores"
        panels=a.panel or list(SOURCE)
        generate(a.series,a.archive or DATA/("inference" if a.series==10 else "regraft"),
                 a.positions or DATA/"positions"/name,a.extensions or DATA/"extensions"/name,dest,tmp,panels)
        if not a.output:
            old=a.verify or DATA/"compromise"/name/"scores"
            hashes=lambda d:{x.relative_to(d):check_file(x) for x in d.rglob("*") if x.is_file()}
            if a.panel:
                for x in dest.rglob("*.tsv.gz"):
                    ensure(check_file(x)==check_file(old/x.relative_to(dest)),"changed scores")
            else:
                ensure(hashes(old)==hashes(dest),"changed score vectors")
            print("verified")
