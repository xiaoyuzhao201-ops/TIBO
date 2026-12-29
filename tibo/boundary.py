"""Read G40/G41 global membership results, literal explanations and original locus integers."""

import argparse
import json
from collections import Counter
from pathlib import Path

from .boundary_counts import COUNTS
from .boundary_input import Design,FOCUS,LAYERS,SOURCES,VERSION
from .boundary_logic import POLICIES,Framework,requirements
from .boundary_results import RESULTS
from .boundary_scores import SCORES
from .boundary_trace import cell_key,compelling,selected_cells,supports
from .early_decisions import source
from .sensitivity_counts import Alternate,REPLACE,COUNTS as OTHER_COUNTS,VERSION as OTHER_VERSION
from .sensitivity_results import PANELS,RESULTS as OTHER_RESULTS,STRATEGIES,block_source
from .sensitivity_scores import SCORES as OTHER_SCORES
from .systematics import dump,ensure,rows


def context(treatment,layer,policy):
    ensure(treatment in PANELS and layer in LAYERS,"unrecognized study or layer")
    original=treatment=="g40"
    ensure(policy in (POLICIES if original else STRATEGIES),"unavailable strategy")
    folder=RESULTS if original else OTHER_RESULTS
    def select(r):
        return r["layer"]==layer and r["policy"]==policy and r.get("panel","g40")==treatment
    row,=(r for r in rows(source(folder,"summary.tsv")) if select(r))
    return {"version":VERSION if original else OTHER_VERSION,"treatment":treatment,**row}


def resolve_member(d,item):
    value=d.unit.get(item,item)
    block=d.block.get(value,value)
    ensure(block in d.blocks,"select a supplemental tbu, tbm or G28 block")
    return block,value if value in d.block else None


def panel_set(treatment):
    return tuple(treatment if REPLACE.get(treatment)==p else p for p in SOURCES)


def evidence(d,treatment,mode,requests):
    groups={(n,b) for n,b,act in requests}
    nodes={n for n,b in groups}
    panels=panel_set(treatment)
    for origin in ([SCORES,OTHER_SCORES] if treatment!="g40" else [SCORES]):
        for r in rows(source(origin,"profiles.tsv.gz")):
            if r["node"] in nodes and r["panel"] in panels:
                b=d.block[r["unit"]]
                if (r["node"],b) not in groups:
                    continue
                action=compelling(r,mode)
                if (r["node"],b,"") in requests or action and (r["node"],b,action) in requests:
                    yield {**r,"block":b,"action":action}


def inspect_locus(d,profile,locus,folder):
    key=cell_key(profile)
    if folder:
        other=profile["panel"] in REPLACE
        data=selected_cells(folder,d,{key},profile["panel"],OTHER_COUNTS if other else COUNTS)
    else:
        from .branch_support import OUTPUT
        data=(r for r in rows(source(OUTPUT,"cells.tsv.gz")) if cell_key(r)==key)
    matches=[r for r in data if r["locus"]==locus]
    ensure(len(matches)==1,"locus outside the local evidence. Use --cells with its study tape or check the marker ID")
    r=matches[0]
    answer={k:int(r[k]) for k in ("position","x","z","y","d","A","B","C","U")}
    dims=("e","A","C","D") if r["question"]=="O" else ("L","R","e","C")
    return {"record":r["record"],"panel":r["panel"],"question":r["question"],
            "locus":locus,"position":answer["position"],
            "visible":dict(zip(dims,(answer[k] for k in ("x","z","y","d")),strict=True)),
            "measured":bool(sum(answer[k] for k in "ABCU")),"counts":{k:answer[k] for k in "ABCU"}}


def query(node=None,*,treatment="g40",layer="strict",policy="split",member=None,panel=None,question=None,
          locus=None,cells=None,include_blocks=False):
    summary=context(treatment,layer,policy)
    ensure(not cells or locus,"select a locus for integer lookup")
    ensure(not locus or (member and panel and question),"locus requires member, panel and question")
    data={"analysis":summary}
    if node is None:
        ensure(not any((member,panel,question,include_blocks)),"select a G10 node")
        return data
    d=Design() if treatment=="g40" else Alternate()
    ensure(node in d.tree.parent and d.tree.children[node],"unknown G10 internal node")
    f=Framework(d,layer)
    assigned=requirements(block_source(treatment))
    result=next(f.analyses(assigned[layer],[policy]))[1]
    ensure(int(summary["feasible"])==result.feasible and int(summary["conflicts"])==len(result.conflicts)
           and int(summary["requests"])==len(result.requirements),"unexpected analysis")
    c=d.claims[layer].get(node)
    data["target"]=dict(node=node,anchor_count=d.tree.n(node),anchor_id=d.tree.records[node]["key"],
                     g28=c.status if c else "outside_candidates",g37_kept=bool(c and c.kept))
    data["global_solution"]=result.feasible
    if node not in f.nodes:
        data["membership"]=None
        ensure(not any((member,panel,question,locus)),"target has no active G40 domain")
        return data
    block,u=resolve_member(d,member) if member else (None,None)
    ensure(not member or (node,block) in f.id,"selected block is not optional here")
    if panel:
        ensure(panel in panel_set(treatment),"panel not present in this treatment")
    if question:
        ensure(question in ("O","I"),"unknown question")
    data["target"].update(g28_ways=str(c.ways),optional_blocks=len(f.indices[node]))
    if result.feasible:
        low,high,ways=f.bounds(node,result)
        core=d.core(node)
        data["membership"]=dict(min_units=len(core|low),max_units=len(core|high),
                          min_records=sum(len(d.records[k]) for k in core|low),
                          max_records=sum(len(d.records[k]) for k in core|high),
                          low=d.group(core|low),high=d.group(core|high),ways=str(ways),unique=ways==1)
    else:
        data["membership"]=None
        data["conflicts"]=[r for r in sorted(f.conflicts(result)) if
                  any(r[i]==node and (not block or r[i+1]==block) for i in (0,3))]
    selected=[k for k in f.indices[node] if not block or f.key[k][1]==block]
    def state(i):
        if not result.feasible:
            return "infeasible"
        return "in" if i in result.yes else "out" if i in result.no else "open"
    data["block_totals"]=dict(Counter(state(i) for i in f.indices[node]))
    if include_blocks or block:
        data["blocks"]=[dict(block=f.key[i][1],units=sorted(d.blocks[f.key[i][1]]),
                 state=state(i),applied=[s for s in ("in","out") if (i,s) in result.requirements],
                 deferred=[s for s in ("in","out") if (i,s) in result.deferred]) for i in selected]
    if block:
        evidence_keys={(node,block,"")}
        if result.feasible:
            proof=[r for r in supports(f,result,[node]) if r["block"]==block]
            data["proofs"]=proof
            evidence_keys.update((r["source_node"],r["source_block"],r["source_action"]) for r in proof)
        elif "conflicts" in data:
            evidence_keys.update(tuple(r[i:i+3]) for r in data["conflicts"] for i in (0,3))
        profiles=list(evidence(d,treatment,policy.split("_")[0],evidence_keys))
        data["profiles"]=[r for r in profiles if (not panel or r["panel"]==panel) and
                          (not question or r["question"]==question)]
        data["selected_unit"]=u
        if locus:
            match=[r for r in data["profiles"] if r["node"]==node and r["block"]==block and (not u or r["unit"]==u)]
            ensure(len(match)==1,"select a single registered tbu and its available panel")
            data["cell"]=inspect_locus(d,match[0],locus,cells)
    else:
        ensure(not (panel or question),"select a G28 block or a registered unit")
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("node",nargs="?")
    p.add_argument("--treatment",choices=PANELS,default="g40")
    p.add_argument("--layer",choices=LAYERS,default="strict")
    p.add_argument("--policy",choices=POLICIES,default="split")
    p.add_argument("--member")
    p.add_argument("--panel")
    p.add_argument("--question",choices=("O","I"))
    p.add_argument("--locus")
    p.add_argument("--cells",type=Path)
    p.add_argument("--include-blocks",action="store_true")
    try:
        print(dump(query(**vars(p.parse_args()))))
    except ValueError as err:
        p.error(str(err))
