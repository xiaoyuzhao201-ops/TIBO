"""G45. Trace all newly induced clades to the original G40 evidence and integer columns."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS,Design,SOURCES
from .boundary_logic import Framework,requirements
from .boundary_scores import SCORES,classify
from .boundary_trace import cell_key,compelling,selected_cells,supports
from .branch_histories import HOME,RESULTS,VERSION
from .early_decisions import source
from .placement_input import STRATEGY
from .systematics import dump,ensure,rows

OUTPUT=HOME/"support"


def explain(d):
    demands=requirements(source(SCORES,"blocks.tsv.gz"))
    selected=list(rows(source(RESULTS,"branches.tsv")))
    for layer in LAYERS:
        frame=Framework(d,layer)
        policy=STRATEGY[layer]
        result=next(frame.analyses(demands[layer],[policy]))[1]
        branches={r["node"]:r for r in selected if r["layer"]==layer}
        for n,row in branches.items():
            low,high,ways=frame.bounds(n,result)
            ensure(ways==1 and frame.nodes[n].ways>1 and d.group(d.core(n)|low)==row["group"],
                   "not a new complete group")
        seen=set()
        for item in supports(frame,result,branches):
            target=branches[item["node"]]
            seen.add((item["node"],item["block"]))
            yield dict(layer=layer,policy=policy,bit=target["bit"],**item)
        ensure(seen=={frame.key[i] for n in branches for i in frame.indices[n]},"some blocks not fixed")


def profiles(d,proofs):
    needs={(r["source_node"],r["source_block"],r["source_action"]) for r in proofs}
    wanted={k[:2] for k in needs}|{(r["node"],r["block"]) for r in proofs}
    touched=set()
    for r in rows(source(SCORES,"profiles.tsv.gz")):
        block=d.block[r["unit"]]
        if (r["node"],block) not in wanted:
            continue
        action=compelling(r,"split")
        key=r["node"],block,action
        if key in needs:
            touched.add(key)
        yield dict(**r,block=block,action=action)
    ensure(touched==needs,"an inferred direction is missing its original profile")


def margins(raw,profiles_):
    trail=defaultdict(list)
    for r in raw:
        trail[cell_key(r)].append(r)
    for r in profiles_:
        data=trail.pop(cell_key(r))
        seen=[]
        for i,item in enumerate(data):
            denom=prod(int(item[k]) for k in ("x","z","y","d"))
            ensure(i==int(item["position"]) and item["record"]==r["record"] and int(item["tip"])==int(r["tip"])
                   and denom==sum(int(item[k]) for k in "ABCU"),"column mismatch")
            if denom:
                seen.append((i,denom,*[int(item[k]) for k in "ABC"]))
        expected=tuple((int(r[k]) if k in ("n","n0","n1") else r[k]) for k in ("n","vote","n0","half0","n1","half1"))
        ensure(classify(seen)==expected,"archived integer profiles do not match")
        for half,(a,b) in enumerate((("n","vote"),("n0","half0"),("n1","half1"))):
            first=last=which=""
            if r[b] in ("A","B","C"):
                j=2+"ABC".index(r[b])
                x=[(Fraction(t[j],t[1]),t[0]) for t in seen if not half or t[0]%2==half-1]
                total=sum(v for v,k in x)
                top=max(v for v,k in x)
                first=total/len(x)
                last=(total-top)/(len(x)-1)
                which=next(data[k]["locus"] for v,k in x if v==top)
                ensure(last>Fraction(1,2),"non-robust decision")
            yield dict(node=r["node"],panel=r["panel"],unit=r["unit"],question=r["question"],
                       subset=("all","even","odd")[half],loci=r[a],vote=r[b],mean=str(first),worst=str(last),
                       first_worst_locus=which)
    ensure(not trail,"unexpected evidence column")


def run(directory=None,out=None):
    d=Design()
    proofs=list(explain(d))
    summary=list(profiles(d,proofs))
    columns={cell_key(r) for r in summary}
    if directory:
        raw=[r for p in SOURCES for r in selected_cells(directory,d,columns,p)]
    else:
        ensure(out is None,"all integer columns required to export")
        raw=list(rows(source(OUTPUT,"cells.tsv.gz")))
    decisions=list(margins(raw,summary))
    meta={"version":VERSION,"proofs":len(proofs),"variables":len({(r["layer"],r["node"],r["block"]) for r in proofs}),
          "profiles":len(summary),"cells":len(raw),"by_mechanism":dict(Counter(r["kind"] for r in proofs))}
    return deliver(out or OUTPUT,{"proofs":proofs,"profiles":summary,"cells":raw,"margins":decisions,
                                  "summary.json":dump(meta)},out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(run(a.cells,a.out))
