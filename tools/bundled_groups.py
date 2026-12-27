"""Test simultaneous realization of screened groups under three insertion assumptions."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from extend_roster import (stores,files,register,Universe,DATA,rows,dump,check_file,limits,
                           ensure,Index,anchor_map)
from tibo.systematics.bundles import conditions,dependence,REGIMES,groups,options,intersections,pin,placements,certificates


def accepted(results):
    return {r["id"] for r,_ in results if r["decision"]!="peer_crossing"}


def verify_embedded(t,results):
    ensure(all(k in t.records and set(t.descendants(k))==group for k,group in
                   ((r["id"],g) for r,g in results if r["decision"]!="peer_crossing")),"bundle clade changed")


def evaluate(inputs,world,families,mode,ext,compatible,prior,out,screened):
    basis=None
    common=set(families)
    fits=[]
    for label,file,_ in inputs:
        choices=ext/(label+"-choices.tsv.gz")
        profiles=compatible/(label+"-profiles.tsv.gz")
        t=Index(rows(file))
        keys=anchor_map(t,world.labels)
        if basis is None:
            basis={keys[r["anchor"]]:(r["anchor"],r["anchor_id"]) for r in rows(ext/"anchors.tsv.gz")}
        old=list(options(mode,world.queries,rows(choices),rows(profiles),len(t.pre)))
        edges=intersections(families,old)
        common.intersection_update(k for k,x in edges.items() if x)
        fits.append((label,file,old,edges))
    loose=[]
    bound=[]
    info=[]
    for label,file,old,edges in fits:
        t=Index(rows(file))
        keys=anchor_map(t,world.labels)
        assigned,owner,new=pin(families,common,edges,old)
        stores(out/(label+"-groups.tsv.gz"),certificates(families,edges,assigned))
        stores(out/(label+"-units.tsv.gz"),placements(world.queries,old,owner,new))
        for result,choices in ((loose,old),(bound,new)):
            trial={keys[v]:pair for v,pair in limits(t,choices) if keys[v] in basis}
            ensure(trial.keys()==basis.keys(),"a core split vanished in a tied fit")
            result.append(trial)
        info.append(dict(label=label,anchor=check_file(file),impossible=sum(not v for v in edges.values()),
              narrower=sum(a!=b for a,b in zip(old,new,strict=True)),original=sum(map(len,old)),
              positions=sum(map(len,new)),fixed=sum(len(s)==1 for s in new)))
    before=list(world.decisions(basis,loose))
    after=list(world.decisions(basis,bound))
    unbound,kept=accepted(before),accepted(after)
    ensure(unbound<=kept and not kept.intersection(common),"a group was lost or conflated")
    ensure(unbound==prior if mode!="guarded" else unbound<=prior,"withdrawals or baseline changed")
    added=[]
    for k in sorted(common):
        rec=screened.records[k]
        u=frozenset(world.queries[j] for j in families[k])
        added.append((dict(id=k,anchor="",endpoint="P",units=len(u),occurrences=int(rec["occurrences"]),
                    decision="retained"),u))
    table=list(world.hierarchy(after+added))
    tree=Index(table)
    verify_embedded(tree,before)
    verify_embedded(tree,after+added)
    ensure(tree.leaf.keys()==screened.leaf.keys() and tree.root==screened.root,"different register")
    stores(out/"hierarchy.tsv.gz",table)
    stores(out/"decisions.tsv.gz",(r for r,_ in after))
    stores(out/"baseline.tsv.gz",(r for r,_ in before))
    anchor_keys={v[0]:k for k,v in basis.items()}
    ids={q:j for j,q in enumerate(world.queries)}
    targets={r["id"]:(anchor_keys[r["anchor"]],sum(1<<ids[q] for q in g if q in ids))
             for r,g in after if r["id"] in kept-unbound}
    terms=defaultdict(dict)
    for (label,file,old,edges),before_trial,after_trial in zip(fits,loose,bound,strict=True):
        t=Index(rows(file))
        reverse={m:k for k,m in anchor_map(t,world.labels).items() if m in basis}
        for key,clauses in conditions(t,world.queries,families,edges,assigned,before_trial,after_trial,reverse,targets):
            terms[key][label]=clauses
    impact=list(dependence(terms))
    ensure(len(impact)==len(targets) and all(r["minimum"]>=1 for r in impact),"missing co-insertion assumption")
    if impact:
        stores(out/"dependence.tsv.gz",impact)
    else:
        from score_loci import writer
        with writer(out/"dependence.tsv.gz") as f:
            f.writerow("id minimum necessary essential components conditions".split())
    summary=dict(fits=info,unbundled=len(unbound)-1,anchored=len(kept)-1,extra=len(kept-unbound),
         vetoed=len(after)-len(kept),possible=len(common),failed=len(families)-len(common),
         components=len(set(assigned.values())),members=len(owner),retained=len(kept|common)-1,
         largest_fan=max(map(len,tree.children.values())),root_fan=len(tree.children[tree.root]),
         in_every_withdrawal_only=len(prior-unbound) if mode=="guarded" else 0)
    print(mode,summary,flush=True)
    return summary,unbound,kept,common


def pilot(series,archive,positions,ext,compatible,screened,out,extent=None):
    world=Universe(register(extent)[0],extent)
    original=Index(rows(screened/"hierarchy.tsv.gz"))
    families=groups(original,world.queries)
    status=list(rows(compatible/"sensitivity.tsv.gz"))
    wanted=dict(wide={r["id"] for r in status if r["strict"]=="1"},
                guarded={r["id"] for r in status if r["all_modes"]=="1"},
                compatible={r["id"] for r in status if r["compatible"] in ("root","retained")})
    inputs=list(files(archive,positions,series))
    report=dict(method="joint-edge-1",basis=series,labels_used=False,screened=check_file(screened/"hierarchy.tsv.gz"),
        tested=len(families),modes={})
    classes={}
    for mode in REGIMES:
        d=out/mode
        d.mkdir()
        report["modes"][mode],unbound,kept,common=evaluate(inputs,world,families,mode,ext,compatible,
                                                        wanted[mode],d,original)
        classes[mode]={**dict.fromkeys(kept,"anchored"),**dict.fromkeys(unbound,"baseline"),**dict.fromkeys(common,"pure")}
        ensure(wanted["wide"]<=unbound,"lost strict groups")
        if series==10 and mode=="guarded":
            ensure(unbound==wanted[mode] and len(unbound-wanted["wide"])==52,"G10 withdrawal check failed")
    for a,b in zip(REGIMES,REGIMES[1:]):
        ensure({k for k,v in classes[a].items() if v=="baseline"}<={k for k,v in classes[b].items() if v=="baseline"}
           and {k for k,v in classes[b].items() if v=="pure"}<={k for k,v in classes[a].items() if v=="pure"},
           "unexpected failure of monotonicity")
    def compare():
        for k in sorted(set(families).union(*classes.values())):
            yield dict(id=k,screened=int(k in families),**{m:by.get(k,"absent") for m,by in classes.items()})
    stores(out/"comparison.tsv.gz",compare())
    (out/"summary.json").write_text(dump(report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    for k in ("archive","positions","extensions","compatible","screened","output","verify"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"fit"
        dest.mkdir(parents=True)
        base=a.archive or DATA/("inference" if a.series==10 else "regraft")
        pilot(a.series,base,a.positions or DATA/"positions"/name,a.extensions or DATA/"extensions"/name,
              a.compatible or DATA/"compatible"/name,a.screened or DATA/"screened"/name,dest)
        if not a.output:
            old=a.verify or DATA/"bundled"/name
            hashes=lambda root:{p.relative_to(root):check_file(p) for p in root.rglob("*") if p.is_file()}
            ensure(hashes(old)==hashes(dest),"joint insertions differ")
            print("verified")
