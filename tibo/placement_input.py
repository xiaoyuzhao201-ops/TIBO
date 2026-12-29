"""G42. Closed placement domains for one fixed G29 slice. No trait data used here."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_input import Design, FOCUS, LAYERS, STUDY
from .boundary_logic import Framework, requirements
from .early_decisions import source
from .habitat_trees import induce
from .histories import Slice, slices
from .sensitivity_read import reconstruct
from .sensitivity_results import block_source, lines, PANELS, RESULTS as G41
from .systematics import dump, ensure, rows
from .systematics.tree import Index

HOME=STUDY/"g42"
INPUT=HOME/"positions"
VERSION="g20261227.42"
STRATEGY={"working":"split_deferred","strict":"split"}


@dataclass
class Space:
    """All internal nodes retained. The first location in each domain is the forced top."""
    root:str
    parent:dict
    anchors:dict
    blocks:dict
    options:dict

    @property
    def count(self):
        return prod(len(v) for v in self.options.values())

    def check(self):
        ensure(self.parent.get(self.root)=="" and list(self.parent)[0]==self.root,"invalid root")
        seen={""}
        degree=defaultdict(int)
        for n,p in self.parent.items():
            ensure(n not in seen and p in seen,"unordered or cyclic backbone")
            seen.add(n)
            degree[p]+=1
        for u,p in self.anchors.items():
            ensure(p in self.parent and u not in self.parent,"missing anchor owner")
            degree[p]+=1
        ensure(all(degree[n]>=2 for n in self.parent),"not a branching backbone")
        ensure(self.blocks.keys()==self.options.keys(),"missing block")
        leaves=set(self.anchors)
        for b,units in self.blocks.items():
            ensure(units and len(set(units))==len(units) and leaves.isdisjoint(units),"overlapping blocks")
            leaves.update(units)
            visited=set()
            for n in self.options[b]:
                ensure(n in self.parent and n not in visited and (not visited or self.parent[n] in visited),
                       "a disconnected or repeated placement")
                visited.add(n)
            ensure(visited,"empty domain")
        ensure(leaves.isdisjoint(self.parent),"name collision")
        return frozenset(leaves)

    def realize(self,choice):
        ensure(choice.keys()==self.options.keys(),"not one placement per block")
        records=[dict(id=n,parent=p,sample="") for n,p in self.parent.items()]
        records.extend(dict(id=u,parent=p,sample=u) for u,p in self.anchors.items())
        for b,units in self.blocks.items():
            p=choice[b]
            ensure(p in self.options[b],"illegal position")
            records.extend(dict(id=u,parent=p,sample=u) for u in units)
        return Index(records)

    def geometry(self):
        return tuple(self.parent.items()),tuple(self.anchors.items()),tuple(self.blocks.items()),tuple(self.options.items())


def conditioned(frame,base,old):
    """Check the hypotheses for a product of free *block placements*, not free node bits."""
    d=frame.d
    ensure(base.feasible and FOCUS in frame.nodes,"inapplicable policy")
    forced=tuple((i,"out") for i in frame.indices[FOCUS])
    state=frame.closure.solve(tuple(base.requirements)+forced)
    ensure(state.feasible,"the G29 slice does not extend")
    units=frozenset(old.records)
    anchors=d.core(FOCUS)
    extras=units-anchors
    ensure(len(anchors)==301 and len(extras)==61 and
           all(set(d.records[u])==old.records[u] for u in units),"different empirical slice")
    lo,hi,n=frame.bounds(FOCUS,state)
    ensure(lo==hi==extras and n==1,"conditional membership is not the requested root")
    blocks={b:tuple(sorted(d.blocks[b])) for b in sorted({d.block[u] for u in extras})}
    ensure(len(blocks)==48 and set().union(*map(set,blocks.values()))==extras,"a split G28 block")
    nodes={FOCUS:""}
    for node,p in frame.parent.items():
        if p in nodes:
            nodes[node]=p
    ensure(set(nodes)=={n for n in frame.nodes if FOCUS in d.tree.path(n)},"projection error")
    owners={}
    for u in sorted(anchors):
        owners[u]=next(v for v in reversed(d.tree.path(d.tree.leaf[d.anchor[u]])) if v in nodes)
    obligations=defaultdict(list)
    possible=defaultdict(list)
    free=set()
    for node in nodes:
        c=frame.nodes[node]
        low,high,ways=frame.bounds(node,state)
        ensure(low<=high<=extras,"outside unit in a descendant")
        fixed=set()
        open_units=set()
        for b,us in blocks.items():
            part=d.blocks[b]
            if part&low:
                ensure(part<=low,"partly fixed block")
                obligations[b].append(node)
                fixed.update(part)
            elif part&high:
                i=frame.id[node,b]
                ensure(part<=high and i not in state.yes and i not in state.no,"partly free block")
                possible[b].append(node)
                free.add(i)
                open_units.update(part)
        ensure(fixed==low and fixed|open_units==high,"extra lower or upper residue")
        here={i for i in frame.indices[node] if i not in state.yes and i not in state.no}
        ensure(here<=free and 1<<len(here)==ways,"ordered choices require coupled placement")
    # Every remaining positive implication is a step up the same block's
    # selected path. No other unresolved block or external choice is needed.
    for i in free:
        node,b=frame.key[i]
        for j in frame.closure.edges[i]:
            if j not in state.yes:
                ensure(j in free and frame.key[j]==(nodes[node],b),"nonlocal free implication")
        for j in frame.closure.mutex.get(i,()):
            if j not in state.no:
                other,block=frame.key[j]
                ensure(j in free and block==b and nodes[other]==nodes[node],"external exclusion")
    options={}
    for b in blocks:
        path=obligations[b]
        ensure(path and path[0]==FOCUS and all(nodes[c]==a for a,c in zip(path,path[1:])),
               "fixed membership chain")
        options[b]=(path[-1],*possible[b])
        # One possible deepest owner corresponds to exactly its optional
        # ancestor path. Check this using the original transitive graph.
        for k in possible[b]:
            actual=frame.closure.implied[frame.id[k,b]]-state.yes
            want={frame.id[p,b] for p in d.tree.path(k) if p in possible[b]}
            ensure(actual==want and actual<=free,"unresolved prerequisite outside the path")
    space=Space(FOCUS,nodes,owners,blocks,options)
    ensure(space.check()==units,"missing leaf")
    smallest=space.realize({b:p[0] for b,p in options.items()})
    for n in nodes:
        ensure(set(smallest.descendants(n))==d.core(n)|frame.bounds(n,state)[0],"minimum not realizable")
    return space


def materialize(d,old):
    frames={layer:Framework(d,layer) for layer in LAYERS}
    reference={(r["panel"],r["layer"],r["policy"]):r for r in rows(source(G41,"summary.tsv"))}
    for panel in PANELS:
        matrix=requirements(block_source(panel))
        shelves=defaultdict(list)
        for row in lines(reconstruct(panel,"trees")):
            if row["policy"]==STRATEGY[row["layer"]]:
                shelves[row["layer"]].append(row)
        for layer,frame in frames.items():
            policy=STRATEGY[layer]
            ans=dict(frame.analyses(matrix[layer],("split","split_deferred")))
            base=ans[policy]
            for p,y in ans.items():
                test=reference[panel,layer,p]
                ensure(int(test["feasible"])==y.feasible and int(test["conflicts"])==len(y.conflicts)
                       and int(test["requests"])==len(y.requirements),"G41 policy mismatch")
            space=conditioned(frame,base,old)
            tree=Index(shelves[layer])
            ensure(set(tree.tips)==d.records.keys(),"incomplete unique tree")
            view=panel+"."+layer+".unique"
            branches,facts=induce(view,tree,old.records,old.coding,policy,False,"unique")
            ensure(facts["boundary"] in ("compatible","exact"),"contradiction with a feasible target")
            Slice(branches,facts)
            print(panel,layer,len(space.parent),space.count,facts["boundary"],flush=True)
            yield panel,layer,policy,len(ans["split"].conflicts),len(base.deferred),space,branches,facts


def prepare(out=None):
    old=slices()["g28_working"]
    tables=defaultdict(list)
    for panel,layer,policy,clashes,deferred,space,branches,facts in materialize(Design(),old):
        tag=dict(panel=panel,layer=layer,policy=policy)
        tables["cases"].append(dict(**tag,conflicts=clashes,deferred=deferred,groups=len(space.parent),
            anchors=len(space.anchors),blocks=len(space.blocks),moving=sum(len(v)>1 for v in space.options.values()),
            placements=space.count))
        tables["backbone"].extend(dict(**tag,node=k,parent=v) for k,v in space.parent.items())
        tables["anchors"].extend(dict(**tag,unit=u,parent=p) for u,p in space.anchors.items())
        tables["domains"].extend(dict(**tag,block=b,units=",".join(space.blocks[b]),top=values[0],
            n=len(values),owners=",".join(values)) for b,values in space.options.items())
        tables["unique"].extend(branches)
        tables["views"].append(facts)
    return deliver(out or INPUT,dict(tables)|{"summary.json":dump({"version":VERSION,"root":FOCUS,
                              "counts":{k:len(v) for k,v in tables.items()}})},out is None)


def products():
    groups=defaultdict(lambda:defaultdict(list))
    for name in ("backbone","anchors","domains","cases"):
        for r in rows(source(INPUT,name+".tsv.gz")):
            groups[r["panel"],r["layer"],r["policy"]][name].append(r)
    branches=defaultdict(list)
    for row in rows(source(INPUT,"unique.tsv.gz")):
        branches[row["view"]].append(row)
    views={v["view"]:Slice(branches[v["view"]],v) for v in rows(source(INPUT,"views.tsv.gz"))}
    for panel in PANELS:
        for layer,policy in STRATEGY.items():
            tag=panel,layer,policy
            r=groups.pop(tag)
            case,=r["cases"]
            parent={i["node"]:i["parent"] for i in r["backbone"]}
            anchors={i["unit"]:i["parent"] for i in r["anchors"]}
            blocks={i["block"]:tuple(i["units"].split(",")) for i in r["domains"]}
            options={i["block"]:tuple(i["owners"].split(",")) for i in r["domains"]}
            space=Space(FOCUS,parent,anchors,blocks,options)
            view=views.pop(panel+"."+layer+".unique")
            ensure(space.check()==view.records.keys() and len(view.records)==362 and len(anchors)==301
                   and space.count==int(case["placements"]) and len(parent)==int(case["groups"])
                   and len(blocks)==48 and all(i["top"]==options[i["block"]][0] and
                   int(i["n"])==len(options[i["block"]]) for i in r["domains"]),"incorrect case")
            yield tag,case,space,view
    ensure(not groups and not views,"unexpected study design")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    print(prepare(p.parse_args().out))
