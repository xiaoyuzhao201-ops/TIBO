"""Retain separately labelled groups robust to uncertainty in study importance."""
import argparse
from collections import Counter
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from extend_roster import (stores,files,register,Universe,DATA,rows,dump,read,check_file,
                           ensure,Index,anchor_map,boundary_records)
from tibo.systematics.compatibility import patterns,STUDIES,MODES


def pilot(series,archive,positions,ext,out,extent=None):
    world=Universe(register(extent)[0],extent)
    old=Index(rows(ext/"hierarchy.tsv.gz"))
    previous={k for k in old.pre if old.children[k]}
    basis=None
    trials={k:[] for k in MODES}
    info=[]
    for label,file,source in files(archive,positions,series):
        tree=Index(rows(file))
        keys=anchor_map(tree,world.labels)
        if basis is None:
            basis={keys[r["anchor"]]:(r["anchor"],r["anchor_id"]) for r in rows(ext/"anchors.tsv.gz")}
        cases=list(patterns(tree,world,rows(ext/(label+"-choices.tsv.gz")),source))
        stores(out/(label+"-profiles.tsv.gz"),(r for r,_ in cases))
        summary=dict(label=label,anchor=check_file(file),profiles=sum(r["profiles"] for r,_ in cases),
             maximum=max(r["profiles"] for r,_ in cases),narrower=sum(r["compatible_n"]<r["original_n"] for r,_ in cases),
             original=sum(r["original_n"] for r,_ in cases),positions=sum(r["compatible_n"] for r,_ in cases),
             fixed=sum(r["compatible_n"]==1 for r,_ in cases),
             inconsistent=sum(r["inconsistent"] for r,_ in cases),
             conflict_units=sum(bool(r["inconsistent"]) for r,_ in cases),
             never_joint=sum(r["inconsistent"]==r["profiles"] for r,_ in cases))
        info.append(summary)
        print(summary,flush=True)
        for mode in MODES:
            proof={}
            boundary=boundary_records(tree,[record[mode] for _,record in cases],keys,basis,proof)
            if mode=="compatible":
                stores(out/(label+"-bounds.tsv.gz"),boundary)
            else:
                for _ in boundary:
                    pass
            ensure(proof.keys()==basis.keys(),"incompatible backbone representative")
            trials[mode].append(proof)
    modes={}
    entries={}
    selected={}
    main=None
    for mode in MODES:
        results=list(world.decisions(basis,trials[mode]))
        decisions={r["id"]:r for r,_ in results}
        ensure(len(results)==len(decisions),"ambiguous membership key")
        entries[mode]=decisions
        selected[mode]={k for k,r in decisions.items() if r["decision"]!="peer_crossing"}
        kept=selected[mode]
        stores(out/(mode+"-decisions.tsv.gz"),decisions.values())
        table=list(world.hierarchy(results))
        t=Index(table)
        ensure(t.leaf.keys()==old.leaf.keys() and t.root==old.root and
               all(k not in kept or set(t.descendants(k))==group for k,group in
                   ((r["id"],g) for r,g in results)),"candidate set differs")
        if mode=="compatible":
            main=t
            ensure(previous<=kept and all(set(old.descendants(k))==set(t.descendants(k)) for k in previous),
                   "a universal cluster disappeared")
            stores(out/"hierarchy.tsv.gz",table)
        modes[mode]=dict(candidates=len(results)-1,retained=len(kept)-1,shared_strict=len(kept&previous)-1,
            shared_primary=len(kept&selected["compatible"])-1,excluded=len(decisions)-len(kept),
            largest_fan=max(map(len,t.children.values())),root_fan=len(t.children[t.root]))
        print(mode,modes[mode],flush=True)
    shared=set.intersection(*selected.values())
    primary=selected["compatible"]
    def status():
        for k in sorted(set.union(*[set(d) for d in entries.values()])):
            yield dict(id=k,strict=int(k in previous),all_modes=int(k in shared),
                  **{mode:table[k]["decision"] if k in table else "absent" for mode,table in entries.items()})
    stores(out/"sensitivity.tsv.gz",status())
    report=dict(method="maximal-support-1",basis=series,prior=check_file(ext/"hierarchy.tsv.gz"),fits=info,
               modes=modes,additional=len(primary-previous),in_all_scenarios=len(shared)-1,
               new_in_all=len(shared-previous),labels_used=False)
    (out/"summary.json").write_text(dump(report))
    print("extra",report["additional"],"all",report["in_all_scenarios"],"new in all",report["new_in_all"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    for k in ("archive","positions","extensions","output","verify"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"fit"
        dest.mkdir(parents=True)
        base=a.archive or DATA/("inference" if a.series==10 else "regraft")
        pilot(a.series,base,a.positions or DATA/"positions"/name,a.extensions or DATA/"extensions"/name,dest)
        if not a.output:
            old=a.verify or DATA/"compatible"/name
            ensure({p.name:check_file(p) for p in old.iterdir()}=={p.name:check_file(p) for p in dest.iterdir()},
                   "consensus differs")
            print("verified")
