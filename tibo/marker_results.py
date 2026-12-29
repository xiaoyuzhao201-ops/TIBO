"""G47. Scenario membership envelopes and source-specific robustness across individual marker removals."""
import argparse
import gzip
from collections import defaultdict,Counter
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design,LAYERS,SOURCES,FOCUS
from .boundary_logic import Framework,Result,requirements
from .boundary_results import RESULTS as G40
from .boundary_scores import SCORES as BASE
from .early_decisions import source
from .marker_counts import HOME,VERSION
from .marker_logic import REFERENCE,activate,check_arithmetic,partition,reconstruct,scenarios,simultaneous,statuses,totals
from .placement_dp import bits
from .placement_input import STRATEGY
from .sensitivity_results import reference as g41
from .systematics import dump,ensure,rows,tsv

RESULTS=HOME/"results"
TARGETS={FOCUS,"i10-n00124","i10-n00092","i10-n00496","i10-n08258","i10-n08415"}


def endpoints(frame,yes,no,node,s):
    indices=frame.indices[node]
    first=s&-s
    proxy=Result(frozenset(),frozenset(),{},frozenset(i for i in indices if yes[i]&first),
                 frozenset(i for i in indices if no[i]&first))
    lo,hi,ways=frame.bounds(node,proxy)
    core=frame.d.core(node)
    low=frame.d.group(lo|core)
    high=low if lo==hi else frame.d.group(hi|core)
    return dict(low=low,high=high,min_units=len(lo|core),max_units=len(hi|core),
                ways=ways,unique=int(ways==1))


def describe(frame,matrix,changes,markers,out,*,baseline=None,canonical=False,targets=TARGETS):
    d,layer=frame.d,frame.layer
    size=len(markers)
    universe=(1<<size)-1
    direct=activate(frame,matrix,changes,universe)
    conflicts,withdrawals,yes,no=simultaneous(frame.closure,direct,universe)
    active=totals(direct.values(),size)
    clashes=totals(conflicts.values(),size)
    deferred=totals(withdrawals.values(),size)
    include=totals(yes,size)
    exclude=totals(no,size)
    for (a,b),s in sorted(conflicts.items()):
        x,y=sorted((frame.literals(a),frame.literals(b)))
        out["conflicts"].append(dict(layer=layer,node=x[0],block=x[1],action=x[2],
                other_node=y[0],other_block=y[1],other_action=y[2],cases=s.bit_count(),mask=format(s,"x")))
    for i,(a,b) in enumerate(zip(yes,no,strict=True)):
        if a not in (0,universe) or b not in (0,universe):
            n,k=frame.key[i]
            out["variables"].append(dict(layer=layer,node=n,block=k,
                  forced_in=format(a,"x"),forced_out=format(b,"x")))
    if baseline is None:
        baseline=rows(source(G40,"members.tsv.gz"))
    frozen={r["node"]:r for r in baseline
            if (r["layer"],r["policy"])==(layer,STRATEGY[layer])}
    previous={r["node"]:r["id"] for r in g41("stable.tsv.gz") if (r["layer"],r["policy"])==(layer,STRATEGY[layer])}
    masks={p:sum(1<<i for i,(s,j,g) in enumerate(markers) if s==p) for p in SOURCES}
    masks["any"]=universe^1
    unique=[{} for _ in markers]
    counts={k:Counter() for k in masks}
    for node,c in sorted(frame.nodes.items()):
        groups=partition(frame.indices[node],yes,no,universe)
        first=frozen.pop(node)
        possible=[]
        for s in groups:
            values=endpoints(frame,yes,no,node,s)
            possible.append((s,values))
            if s&1:
                ensure(all(first[k]==str(values[k]) for k in ("low","high","min_units","max_units")),
                       "different zero-removal boundary "+node)
            if len(groups)>1 or node in targets or (c.ways>1 and values["unique"]):
                out["endpoints"].append(dict(layer=layer,node=node,**values,cases=s.bit_count(),mask=format(s,"x")))
            if values["unique"] and c.ways>1:
                for idx in bits(s):
                    unique[idx][node]=values["low"]
        if c.ways<=1:
            continue
        ensure(possible[0][0]&1,"first cohort changed")
        v=possible[0][1]
        if node in previous:
            ensure(v["unique"] and v["low"]==previous[node],"G41 and G40 base differ")
        for panel,m in masks.items():
            same=lost=changed=gained=0
            for s,item in possible:
                t=m&s
                if v["unique"]:
                    if not item["unique"]:
                        lost|=t
                    elif v["low"]!=item["low"]:
                        changed|=t
                    else:
                        same|=t
                elif item["unique"]:
                    gained|=t
            stats=counts[panel]
            stats["base_new"]+=v["unique"]
            stats["invariant"]+=int(same==m)
            stats["both_checks"]+=int(node in previous and same==m)
            stats["lost_at_least_once"]+=int(bool(lost))
            stats["different_once"]+=int(bool(changed))
            stats["new_at_least_once"]+=int(bool(gained))
            if v["unique"] or gained:
                out["persistence"].append(dict(layer=layer,panel=panel,node=node,
                   original=v["low"] if v["unique"] else "",g41_stable=int(node in previous),
                   identical=same.bit_count(),invariant=int(same==m),unresolved=lost.bit_count(),
                   changed=changed.bit_count(),new=gained.bit_count(),loss_mask=format(lost,"x"),
                   change_mask=format(changed,"x"),gain_mask=format(gained,"x")))
    ensure(not frozen,"missing G40 nodes")
    for i,sig in enumerate(statuses(frame,yes,no,size,canonical=canonical)):
        p,j,g=markers[i]
        digest=sha256("".join(f"{n}\t{v}\n" for n,v in sorted(unique[i].items())).encode()).hexdigest()
        out["solutions"].append(dict(layer=layer,panel=p,position=j,locus=g,requests=active[i],conflicts=clashes[i],
               deferred=deferred[i],forced_in=include[i],forced_out=exclude[i],
               open=len(yes)-include[i]-exclude[i],newly_unique=len(unique[i]),variables_sha256=sig,new_sha256=digest))
        out["runs"].append(dict(case=i,panel=p,position=j,locus=g,layer=layer,hard_feasible=int(not clashes[i]),
             conflicts=clashes[i],deferred=deferred[i],retained=active[i]-deferred[i],unique=frame.base+len(unique[i]),
             newly_unique=len(unique[i]),lost=len(unique[0].keys()-unique[i].keys()),
             different=sum(unique[0][k]!=unique[i][k] for k in unique[0].keys()&unique[i].keys()),
             gained=len(unique[i].keys()-unique[0].keys())))
    for p,m in masks.items():
        all_idx=list(bits(m))
        c=[clashes[i] for i in all_idx]
        n=[len(unique[i]) for i in all_idx]
        out["summary.tsv"].append(dict(layer=layer,panel=p,removals=m.bit_count(),hard_feasible=c.count(0),
             min_conflicts=min(c),max_conflicts=max(c),min_new=min(n),max_new=max(n),**counts[p]))
    print(layer,counts["any"],flush=True)


def compute():
    key=check_arithmetic()
    d=Design()
    markers=scenarios()
    mask_changes=reconstruct(d,markers)
    original=requirements(source(BASE,"blocks.tsv.gz"))
    out=defaultdict(list)
    for layer in LAYERS:
        describe(Framework(d,layer),original[layer],mask_changes[layer],markers,out)
    data=tsv(out["solutions"]).encode()
    ensure(data==gzip.decompress((REFERENCE/"solutions.tsv.gz").read_bytes()),"independent global solutions differ")
    meta={"version":VERSION,"markers":len(markers)-1,"independent_profiles":key,
          "independent_solutions":sha256(data).hexdigest(),"rows":{k:len(v) for k,v in out.items()}}
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(meta)}


def run(out=None):
    return deliver(out or RESULTS,compute(),out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    print(run(p.parse_args().out))
