"""Simultaneous adjustment of supplements from three incomplete nuclear studies.

Each objective is optimized conditional on the full anchor topology. The search
stops only after a complete sweep, with no strictly better one-tip alternative.
"""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from combined_tree import Combined, balance
from combined_scan import scan,proposals,study_counts
from free_ports import compile_program,choose,moved,restrict
from fit_ports import export
from replay_inference import fingerprint
from tibo.systematics import DATA,tsv,check_file,ensure,dump
from tibo.systematics.insertion import UNITS

CASES=tuple(x+"-"+y for x in ("forward","reverse") for y in ("pooled","balanced"))


def solve(c,case,out,scoring,scanning,cap=150):
    start,model=case.split("-")
    w=balance(c.panels,model)
    t=c.initial(start)
    out.mkdir()
    (out/"initial.nwk").write_text(t.newick()+"\n")
    anchor=restrict(t,c.check_anchors)
    expected=None
    paths=[]
    runs=[]
    evidence=[]
    cache={}
    while True:
        step=len(runs)
        ensure(step<cap,"no convergence within resource limit")
        print(case,"scan",step,flush=True)
        target=restrict(t,c.check_anchors)
        per=scan(t,c.panels,scoring,scanning,cache)
        scores={k:sum(r["agree"] for r in p.scores) for k,p in per.items()}
        ensure(expected is None or expected==scores,("unexpected study scores",expected,scores))
        for k,p in per.items():
            evidence.extend(dict(step=step,panel=k,**r) for r in p.scores)
        table=list(proposals(t,c.queries,w,per))
        moves,gain,positive=choose(t,table)
        selection={m["tip"] for m in moves}
        for r in table:
            x=r["tip"]
            paths.append(dict(step=step,unit=c.ids[x],**r,base=anchor[x],edge=target[x],
                              move=int(x in selection)))
        total=sum(w[k]*v for k,v in scores.items())
        record=dict(step=step,tree=fingerprint(t),**scores,total=total,positive=positive,
                    tied=sum(r["ties"]>1 for r in table),extra=sum(r["ties"]-1 for r in table),
                    moved=len(moves),gain=gain,changed=sum(anchor[x]!=target[x] for x in c.queries))
        runs.append(record)
        print(case,record,flush=True)
        if not moves:
            ensure(not gain and not positive and all(r["gain"]==0 for r in table),"unfinished scan")
            break
        expected={k:v+sum(r[k] or 0 for r in moves) for k,v in scores.items()}
        ensure(gain>0 and sum(w[k]*v for k,v in expected.items())==total+gain,"non-improving batch")
        t=moved(t,moves)
    export(out/"choices.tsv.gz",paths)
    export(out/"scores.tsv.gz",evidence)
    (out/"rounds.tsv").write_text(tsv(runs))
    (out/"solution.nwk").write_text(t.newick()+"\n")
    for k,p in per.items():
        (out/(k+".nwk")).write_text(p.projection+"\n")
    report=dict(method="combined-1",case=case,inputs=dict(**c.files,units=check_file(c.extent/"units.tsv.gz" if c.extent else UNITS),
                **{k:p.archive for k,p in c.panels.items()}),terminals=len(c.ids),queries=len(c.queries),
                overlapping=sum(n>1 for n in study_counts(c.panels).values()),
                opportunities={k:p.scale for k,p in c.panels.items()},weights=w,
                changes={k:v-runs[0][k] for k,v in scores.items()},
                first=runs[0]["total"],last=total,gain=total-runs[0]["total"],scans=len(runs),
                moves=sum(r["moved"] for r in runs),tested=len(paths)*(len(t.pre)-2),
                tied=record["tied"],extra=record["extra"],relocated=record["changed"])
    (out/"summary.json").write_text(dump(report))
    return report


def inputs(parser):
    parser.add_argument("--base",type=Path,default=DATA/"inference/scores/candidate.tsv.gz")
    parser.add_argument("--extent",type=Path)
    parser.add_argument("--positions",type=Path,default=DATA/"positions/g10")
    parser.add_argument("--mobile",type=Path,default=DATA/"mobile/g10")


def manifest(folder):
    return {p.name:check_file(p) for p in folder.iterdir()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    inputs(p)
    p.add_argument("--case",action="append",choices=CASES)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"jointfit/g10/fits")
    a=p.parse_args()
    c=Combined(a.base,a.positions,a.mobile,extent=a.extent)
    with TemporaryDirectory() as temp:
        tmp=Path(temp)
        dest=a.output or tmp
        dest.mkdir(parents=True,exist_ok=True)
        score=tmp/"whole"
        scan=tmp/"single"
        compile_program("poly_agreement",score)
        compile_program("poly_regraft",scan)
        for case in a.case or CASES:
            solve(c,case,dest/case,score,scan)
            if not a.output:
                ensure(manifest(dest/case)==manifest(a.verify/case),"different archived search "+case)
                print(case,"verified",flush=True)


if __name__=="__main__":
    main()
