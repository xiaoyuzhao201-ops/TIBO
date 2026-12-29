"""G45. Which new internal branches suffice to reproduce a change in parsimony?"""

import argparse
from collections import Counter,defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS,STUDY
from .boundary_results import RESULTS as G40
from .branch_masks import Cube, at, concrete
from .character import RATES, ROOTS, compact, frontiers, optimum
from .early_decisions import source
from .histories import load
from .placement_input import products
from .placement_results import PRIMARY,TREATMENTS,observations,RESULTS as G42
from .systematics import dump,ensure,rows,tsv

HOME=STUDY/"g45"
RESULTS=HOME/"results"
VERSION="g20261227.45"


def branches(tree):
    return {n:frozenset(tree.descendants(n)) for n in tree.pre if n!=tree.root and tree.children[n]}


def comparisons(old):
    views=defaultdict(dict)
    for (panel,layer,policy),_,space,v in products():
        views[layer][panel]=v
    origins={(r["layer"],r["id"]):r for r in rows(source(G40,"new.tsv.gz"))
             if r["policy"]==("split" if r["layer"]=="strict" else "split_deferred")}
    for layer in LAYERS:
        previous=old["g28_"+layer]
        baseline=branches(previous.tree)
        view=views[layer]["g40"]
        final=branches(view.tree)
        ensure(all(final[k]==v for k,v in baseline.items()),"old branch changed")
        labels=sorted(final.keys()-baseline.keys())
        ensure(len(labels)==(6 if layer=="working" else 17),"wrong number of new branches")
        sources=[]
        for j,k in enumerate(labels):
            origin=view.tree.records[k]["origin"]
            r=origins[layer,origin]
            ensure(int(r["units"])==len(final[k]),"truncated origin")
            sources.append(dict(layer=layer,bit=j,id=k,group=origin,node=r["node"],target=r["target"],
                                units=r["units"],records=r["records"],original_ways=r["original_ways"]))
        conditions=[]
        for panel,v in views[layer].items():
            other=branches(v.tree)
            ensure(previous.records==v.records and previous.coding==v.coding and baseline.keys()<=other.keys()
                   and all(final.get(k)==u for k,u in other.items()),"panel outside contraction family")
            mask=sum(1<<j for j,k in enumerate(labels) if k in other)
            conditions.append(dict(layer=layer,panel=panel,mask=mask,kept=mask.bit_count(),topology=v.info["topology"]))
        yield layer,previous,view,labels,sources,conditions


def as_text(result):
    return str(result[0])+"/"+compact(result[1])


def target_rows(cube,groups,what):
    goal=at(groups,cube.last)
    family=0
    for s,m in groups.items():
        if s==goal or (what=="score" and s[0]==goal[0]):
            family|=m
    cert=cube.certificates(family)
    if what=="score":
        ensure(cube.up(family)==family and cert["obtain"]==cert["retain"],"nonmonotone score")
    return family,cert


def analyze(cube,groups,params,check,output):
    cube.validate(groups)
    full=at(groups,cube.last)
    original=at(groups,0)
    ensure(original==(int(check["g29_score"]),tuple(tuple(map(int,x.split(","))) for x in check["g29_optima"].split("|")))
           and full[0]==int(check["unique_score"]) and compact(full[1])==check["unique_optima"],"G42 control")
    output["digests.tsv"].append(dict(**params,trees=cube.size,sha256=cube.digest(groups)))
    for (score,vs),family in sorted(groups.items()):
        output["classes"].append(dict(**params,score=score,optima=compact(vs),trees=family.bit_count(),
                   first=(family&-family).bit_length()-1,masks=format(family,"x")))
    examples={0,cube.last}
    for what in ("score","exact"):
        family,cert=target_rows(cube,groups,what)
        for kind,subsets in cert.items():
            output["certificates"].append(dict(**params,goal=what,test=kind,count=len(subsets),
                       min_size=min((s.bit_count() for s in subsets),default=""),
                       masks=",".join(map(str,subsets))))
            examples.update((cube.last^s if kind=="lose" else s) for s in subsets)
    for j in range(cube.n):
        paired=list(cube.effects(groups,j))
        costs=Counter()
        for left,right,num,minimum in paired:
            costs[left[0]-right[0]]+=num
        lower=sum(v for k,v in costs.items() if k>0)
        ties=sum(n for a,b,n,m in paired if a[0]==b[0] and a!=b)
        w=1<<j
        biggest=min(m for a,b,n,m in paired if a[0]-b[0]==max(costs))
        example=min((m for a,b,n,m in paired if a[0]==b[0] and a!=b),default="")
        output["effects"].append(dict(**params,bit=j,added=as_text(at(groups,w)),
           removed=as_text(at(groups,cube.last^w)),min_drop=min(costs),max_drop=max(costs),
           max_example=biggest,lower=lower,tie_changes=ties,tie_example=example,
           unchanged=cube.size//2-lower-ties,drop_counts=",".join(f"{k}:{costs[k]}" for k in sorted(costs))))
        if (params["treatment"],params["root"],params["cost"])==PRIMARY:
            examples.update([w,cube.last^w,biggest])
            if example!="":
                examples.add(example)
    return examples


def compute(chen):
    old=load(chen)
    output=defaultdict(list)
    controls={(r["layer"],r["panel"],r["treatment"],r["root"],r["cost"]):r
          for r in rows(source(G42,"controls.tsv.gz"))}
    checked=0
    for layer,previous,view,labels,sources,conditions in comparisons(old):
        output["branches.tsv"].extend(sources)
        output["panels.tsv"].extend(conditions)
        cube=Cube(len(labels))
        for tr in TREATMENTS:
            obs=observations(previous,tr)
            checks={}
            for cost in RATES:
                scores=cube.histogram(view.tree,labels,obs,cost)
                for root,g in scores.items():
                    for r in conditions:
                        v=controls.pop((layer,r["panel"],tr,root,cost))
                        value,vecs=at(g,r["mask"])
                        ensure((str(value),compact(vecs))==(v["unique_score"],v["unique_optima"]),"panel not reproduced")
                        if r["panel"]=="g40":
                            check=v
                    params=dict(layer=layer,treatment=tr,root=root,cost=cost)
                    chosen=analyze(cube,g,params,check,output)
                    for mask in sorted(chosen):
                        if mask not in checks:
                            checks[mask]=frontiers(concrete(view.tree,labels,mask,obs))
                        ensure(optimum(checks[mask],root,cost)==at(g,mask),"fixed contraction disagrees")
                        checked+=1
            print(layer,tr,len(checks),flush=True)
    ensure(not controls,"unexamined panel")
    meta={"version":VERSION,"checks":checked,"observed_subsets":sum(v["trees"] for v in output["digests.tsv"]),
          "rows":{k:len(v) for k,v in output.items()}}
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v)
            for k,v in output.items()}|{"summary.json":dump(meta)}


def run(chen,out=None):
    return deliver(out or RESULTS,compute(chen),out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(run(a.chen,a.out))
