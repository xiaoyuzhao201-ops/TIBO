"""G42. Per-placement optima and reproducible arrangements, without distributing raw character rows."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .character import RATES, ROOTS, compact, frontiers, optimum
from .histories import RESULTS as G29, evidence_name, load
from .placement_dp import score
from .placement_input import HOME, VERSION, products
from .systematics import dump,ensure,rows

RESULTS=HOME/"results"
TREATMENTS=("native","masked","one","direct","screened","direct_screened","marine_broad","submerged")
PRIMARY=("native","0","1:1")


def observations(view,name):
    ensure(name in TREATMENTS,"unknown labeling")
    if name in TREATMENTS[:3]:
        return view.narrow(name)
    trait,scope=field(name)
    obs,conflicts,_=view.treatments[trait,scope]
    ensure(not conflicts,"coding conflict")
    return obs


def field(name):
    if name in ("marine_broad","submerged"):
        return name,"all"
    return "marine",name if name in ("direct","screened","direct_screened") else "all"


def witness(space,example):
    values=",".join(k+"/"+v for k,v in sorted(example.items()))
    tree=space.realize(example)
    body=tree.newick()
    digest=sha256(body.encode()).hexdigest()
    key="a42-"+digest[:20]
    return key,dict(id=key,owners=values,tree=body,sha256=digest)


def bound(hist,reference,unique):
    allpairs=set.union(*(set(v) for score,v in hist))
    common=set.intersection(*(set(v) for score,v in hist))
    def holds(test):
        return "all" if all(test(r) for r in hist) else "some" if any(test(r) for r in hist) else "none"
    return dict(classes=len(hist),min_cost=min(c for c,v in hist),max_cost=max(c for c,v in hist),
                all_vectors=compact(allpairs),common_vectors=compact(common),
                g29_cost=holds(lambda r:r[0]==reference[0]),g29_complete=holds(lambda r:r==reference),
                unique_complete=holds(lambda r:r==unique),one_gain=holds(lambda r:any(x==1 for k,x,y in r[1])))


def compute(chen):
    material=load(chen)
    before={(r["view"],r["field"],r["scope"],r["root"],r["cost"]):(int(r["score"]),r["optima"])
            for r in rows(G29/"exact.tsv.gz") if r["view"] in ("g28_working","g28_strict")}
    tables=defaultdict(list)
    cache={}
    examples={}
    tested=set()
    counts=defaultdict(set)
    for tag,case,space,view in products():
        panel,layer,policy=tag
        old=material["g28_"+layer]
        ensure(old.records==view.records and old.coding==view.coding,"changed G29 coding scope")
        base=dict(panel=panel,layer=layer,policy=policy)
        for treatment in TREATMENTS:
            obs=observations(old,treatment)
            start=dict(**base,treatment=treatment)
            tables["coverage"].append(dict(**start,units=len(old.records),known=len(obs),state1=sum(obs.values()),
                                           observed=evidence_name(obs)))
            earlier=frontiers(old.shape(obs))
            present=frontiers(view.shape(obs))
            for cost in RATES:
                key=space.geometry(),tuple(sorted(obs.items())),cost
                if key not in cache:
                    grouped,choices,info=score(space,obs,cost)
                    labels={}
                    for r,choice in choices.items():
                        v,row=witness(space,choice)
                        ensure(examples.setdefault(v,row)==row,"witness collision")
                        labels[r]=v
                    cache[key]=grouped,labels,info
                grouped,labels,info=cache[key]
                tables["effort"].append(dict(**start,cost=cost,**info))
                for root in ROOTS:
                    params=dict(**start,root=root,cost=cost)
                    baseline=optimum(earlier,root,cost)
                    current=optimum(present,root,cost)
                    if treatment not in ("masked","one"):
                        test=(old.name,*field(treatment),root,cost)
                        ensure(before[test]==(baseline[0],compact(baseline[1])),"G29 control mismatch")
                        tested.add(test)
                    tables["controls"].append(dict(**params,g29_score=baseline[0],g29_optima=compact(baseline[1]),
                           unique_score=current[0],unique_optima=compact(current[1])))
                    hist=grouped[root]
                    tables["limits"].append(dict(**params,**bound(hist,baseline,current)))
                    normalized=[]
                    for (value,vectors),(n,r) in sorted(hist.items()):
                        w=labels[r]
                        portion=Fraction(n,space.count)
                        tables["spectrum"].append(dict(**params,score=value,optima=compact(vectors),placements=n,
                                                       fraction=str(portion),witness=w))
                        normalized.append((value,vectors,portion))
                    counts[layer,treatment,root,cost].add(tuple(normalized))
        print(panel,layer,len(examples),flush=True)
    ensure(len(tested)==108,"missing frozen G29 check")
    tables["witnesses"]=[examples[k] for k in sorted(examples)]
    tables["comparison"]=[dict(layer=k[0],treatment=k[1],root=k[2],cost=k[3],distributions=len(v)) for k,v in counts.items()]
    meta={"version":VERSION,"known_G29_controls":len(tested),"rows":{k:len(v) for k,v in tables.items()},
          "primary":[r for r in tables["limits"] if r["panel"]=="g40" and (r["treatment"],r["root"],r["cost"])==PRIMARY],
          "by_treatment":[r for r in tables["comparison"] if r["distributions"]!=1]}
    return dict(tables)|{"summary.json":dump(meta)}


def run(chen,out=None):
    return deliver(out or RESULTS,compute(chen),out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen",required=True,type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(run(a.chen,a.out))
