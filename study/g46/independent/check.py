"""G46 control using original G40 implication closures and authenticated G40/G41 profiles."""

import argparse
import sys
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_input import Design,SOURCES,LAYERS,FOCUS
from tibo.boundary_logic import Framework,requirements
from tibo.boundary_scores import SCORES
from tibo.early_decisions import source
from tibo.sensitivity_results import PANELS,REPLACE,block_source
from tibo.sensitivity_scores import SCORES as ALT
from tibo.systematics import rows,ensure,tsv
from study.g44.independent.check import raw_solution

FIELDS="panel layer mask policy requests conflicts feasible unique newly_unique variables_sha256 members_sha256".split()


def provenance(d):
    votes=defaultdict(set)
    for folder in (SCORES,ALT):
        for r in rows(source(folder,"profiles.tsv.gz")):
            if r["vote"] in ("B","C") and r["half0"]==r["half1"]==r["vote"]:
                votes[r["panel"]].add((r["node"],d.block[r["unit"]],"out" if r["question"]=="O" else "in"))
    return votes


def run():
    d=Design()
    frames={l:Framework(d,l) for l in LAYERS}
    votes=provenance(d)
    lines=[]
    for layer,frame in frames.items():
        voters={p:{(frame.id[n,b],s) for n,b,s in terms if (n,b) in frame.id} for p,terms in votes.items()}
        cache={}
        for panel in PANELS:
            active=[voters[panel if REPLACE.get(panel)==p else p] for p in SOURCES]
            original=set.union(*active)
            ensure(original==frame.demands(requirements(block_source(panel))[layer])["split"],"all-source disagreement")
            full=frame.closure.solve(original,True)
            for mask in range(8):
                terms=set()
                for i,group in enumerate(active):
                    if mask&(1<<i):
                        terms.update(group)
                for policy in ("split","split_deferred","split_frozen"):
                    key=frozenset(terms-full.deferred if policy=="split_frozen" else terms)
                    deferred=policy=="split_deferred"
                    # Reuse complete logical solutions only if the actual retained set is identical.
                    result=frame.closure.solve(key,deferred)
                    common=dict(panel=panel,layer=layer,mask=mask,policy=policy,requests=len(result.requirements),
                                conflicts=len(result.conflicts),feasible=int(result.feasible))
                    if result.feasible:
                        k=result.requirements
                        if k not in cache:
                            stats=raw_solution(frame,result)
                            lo,hi,ways=frame.bounds(FOCUS,result)
                            cache[k]=dict(unique=stats["unique"],newly_unique=stats["new_unique"],
                                    variables_sha256=stats["variables_sha256"],members_sha256=stats["members_sha256"])
                        values=cache[k]
                        if not mask:
                            ensure(values["newly_unique"]==0 and values["unique"]==frame.base,"baseline drift")
                    else:
                        ensure(policy=="split","residual deferred conflict")
                        values=dict(unique="",newly_unique="",variables_sha256="",members_sha256="")
                    lines.append(dict(**common,**values))
            print(layer,panel,"checked",len(lines),"analyses",flush=True)
    return lines


def check(data,file):
    key=lambda r:tuple(str(r[k]) for k in FIELDS)
    left=sorted(map(key,data))
    ensure(len(left)==len(set(left))==288 and left==sorted(map(key,rows(file))),"mismatched study removal "+str(file))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    p.add_argument("--readback",action="store_true")
    a=p.parse_args()
    ensure(not a.out or not a.readback,"cannot export a readback")
    tab=HERE/"summary.tsv"
    data=list(rows(tab)) if a.readback else run()
    if a.out:
        with a.out.open("x") as f:
            f.write(tsv(data))
    else:
        check(data,tab)
        check(data,HERE.parent/"results/summary.tsv")
