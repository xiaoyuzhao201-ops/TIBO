"""Estimate within-edge binary relationships, holding projected placements fixed.

Emit all optimal subtrees in the full panel, and test every full-panel
optimal split against *all* optimal solutions in each deletion and half.
"""
import argparse
from collections import Counter,defaultdict
from itertools import combinations,groupby
from math import comb,prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from port_counts import compile_cpp,produce
from port_optimum import Optimum,compile_solver
from score_loci import writer
from tibo.systematics import DATA,rows,ensure,check_file,dump,tsv
from tibo.systematics.panels import PANELS
from tibo.systematics.ports import common,profile,decorate


def layout(path,places):
    items=groupby(rows(path),key=lambda r:int(r["edge"]))
    keys=[k for k,v in places.items() if len(v)>1]
    for e,(key,group) in zip(keys,items,strict=True):
        ensure(e==key,"lost or reordered edge")
        n=len(places[e])+2
        values=[]
        for r,subset in zip(group,combinations(range(n),4),strict=True):
            ensure(tuple(int(r[x]) for x in "abcd")==subset,"wrong subset")
            values.append(tuple(int(r[x]) for x in ("ab","ac","bc","u")))
        yield e,n,values


def export(path,table):
    with writer(path) as f:
        for i,r in enumerate(table):
            if i==0:
                f.writerow(r.keys())
            f.writerow(r.values())


def execute(solver,cells,weights,places,genes,tmp):
    inp=tmp/"queries"
    lines=0
    groups=list(layout(weights,places))
    with inp.open("w") as f:
        for e,n,counts in groups:
            lines+=len(counts)
            print(e,n,file=f)
            for r in counts:
                print(*r,file=f)
    stream=tmp/"solutions"
    with inp.open("rb") as f,stream.open("wb") as out:
        subprocess.run([solver,cells,str(len(genes)),str(lines)],stdin=f,stdout=out,check=True)
    return groups,stream


def evaluate(out,groups,stream,genes,places):
    ledger=[]
    summaries=[]
    hypotheses=[]
    names=["all","even","odd",*("omit."+k for k in genes)]
    with stream.open() as raw,writer(out/"tests.tsv.gz") as f:
        f.writerow(["edge","test","ceiling","loss","score","solutions","forced","union","visits","passed"])
        for key,n,counts in groups:
            stages={}
            for j,trial in enumerate(names):
                result=Optimum(raw)
                ensure(result.edge==key and result.n==n,"misaligned fit")
                if not j:
                    complete=result
                    complete.audit(counts)
                    ledger.extend(complete.ledger())
                    stages={k:[] for k in complete.uses}
                else:
                    for m,v in stages.items():
                        v.append(result.stage(m))
                f.writerow([key,trial,result.ceiling,result.loss,result.score,result.trees,len(result.forced),
                            len(result.uses),result.diagnostics["visited"],result.diagnostics["not_pruned"]])
            for m in sorted(stages):
                statuses=stages[m]
                halves="".join(statuses[:2])
                loo="".join(statuses[2:])
                hypotheses.append(dict(edge=key,mask=m,solutions=complete.trees,uses=complete.uses[m],
                    forced=int(m in complete.forced),halves=halves,loo=loo,single_stable=loo.count("F"),
                    stable=int(m in complete.forced and set(statuses)=={"F"})))
            summaries.append(dict(edge=key,queries=",".join(map(str,places[key])),added=n-2,
                terms=len(counts),resolved=sum(sum(r[:3]) for r in counts),unresolved=sum(r[3] for r in counts),
                ceiling=complete.ceiling,score=complete.score,loss=complete.loss,solutions=complete.trees,
                forced=len(complete.forced),union=len(complete.uses),**complete.diagnostics))
        ensure(next(raw,None) is None,"unexpected solver output")
    (out/"groups.tsv").write_text(tsv(summaries))
    export(out/"winners.tsv.gz",ledger)
    return hypotheses,summaries


def panel(key,positions,binary,solver,dest,tmp):
    base=profile(positions,key)
    places=base[3]
    source,peer,_,_,nloci=PANELS[key]
    genes=[r["locus"] for r in rows(DATA/source/"manifest.tsv")]
    ensure(len(genes)==nloci,"wrong locus roster")
    out=dest/key
    out.mkdir()
    parts=tmp/"work"
    parts.mkdir()
    produce(binary,positions,out,key,tmp,parts)
    weights=out/(key+".tsv.gz")
    cells=parts/(key+".u32")
    groups,stream=execute(solver,cells,weights,places,genes,tmp)
    records,summaries=evaluate(out,groups,stream,genes,places)
    checks=list(common(key,base,records))
    export(out/"branches.tsv.gz",checks)
    forced=defaultdict(set)
    for r in checks:
        if r["forced"]:
            forced[r["edge"]].add(r["mask"])
    tree=decorate(key,base,forced)
    ensure(len(tree.pre)==2*len(tree.tips)-1-sum(r["added"]-1-r["forced"] for r in summaries),
           "decorated tree dimensions differ")
    export(out/"tree.tsv.gz",(tree.records[k] for k in tree.pre))
    pure=[r for r in checks if r["kind"]=="pure"]
    stable=[r for r in pure if r["stable"]]
    secure=[r for r in stable if r["edge_placements_stable"]]
    report=dict(method="fixed-port-1",panel=key,reference=peer,tips=len(tree.tips),
        labels=check_file(positions/(peer+"-registry.tsv")),anchor=check_file(positions/(peer+"-tree.tsv")),
        placements=check_file(positions/(key+".tsv")),topologies=check_file(DATA/source/"topologies.tsv.gz"),
        counts=check_file(weights),cells=check_file(cells),loci=nloci,queries=len(base[2]),occupied=len(places),
        groups=len(groups),group_queries=sum(r["added"] for r in summaries),maximum=max(r["added"] for r in summaries),
        tests=len(groups)*(len(genes)+3),ties=prod(r["solutions"] for r in summaries),
        terms=sum(r["terms"] for r in summaries),score=sum(r["score"] for r in summaries),
        loss=sum(r["loss"] for r in summaries),resolved=sum(r["resolved"] for r in summaries),
        unresolved=sum(r["unresolved"] for r in summaries),branches=len(checks),
        forced=sum(r["forced"] for r in checks),stable=sum(r["stable"] for r in checks),
        pure_forced=sum(r["forced"] for r in pure),pure_stable=len(stable),
        pure_stable_edge=len(secure),source_comparison=dict(sorted(Counter(r["published"] for r in secure).items())))
    (out/"summary.json").write_text(dump(report))
    print(key,report,flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positions",type=Path,default=DATA/"positions/g10")
    parser.add_argument("--panel",action="append",choices=PANELS)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--verify",type=Path,default=DATA/"ports/g10")
    a=parser.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=compile_cpp(tmp)
        solver=tmp/"solver"
        compile_solver(solver)
        dest=a.output or tmp
        dest.mkdir(parents=True,exist_ok=True)
        for key in a.panel or PANELS:
            with TemporaryDirectory() as work:
                panel(key,a.positions,exe,solver,dest,Path(work))
            if not a.output:
                actual={f.name:check_file(f) for f in (dest/key).iterdir()}
                expected={f.name:check_file(f) for f in (a.verify/key).iterdir()}
                ensure(actual==expected,"inconsistent fixed-port archive "+key)
                print(key,"verified",flush=True)


if __name__=="__main__":
    main()
