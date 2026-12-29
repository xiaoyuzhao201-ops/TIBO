"""G42. Inspect complete per-placement ties, controls, and a concrete topology."""
import argparse
import json
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .character import RATES,ROOTS,compact,frontiers,optimum
from .early_decisions import source
from .histories import load
from .placement_dp import shape
from .placement_input import HOME,INPUT,VERSION,STRATEGY,products
from .placement_results import RESULTS,TREATMENTS,observations,witness
from .sensitivity_results import PANELS
from .systematics import dump,ensure,rows


def read(name):
    return rows(source(RESULTS,name+".tsv.gz"))


def condition(row):
    return tuple(row[k] for k in ("panel","layer","policy","treatment","root","cost"))


def choices():
    values={}
    for row in read("witnesses"):
        name=row["id"]
        raw=sha256(row["tree"].encode()).hexdigest()
        ensure(name=="a42-"+raw[:20] and raw==row["sha256"] and name not in values,"witness identity")
        items=[x.split("/") for x in row["owners"].split(",")]
        choice=dict(items)
        ensure(len(choice)==len(items)==48,"changed example")
        values[name]=(choice,row)
    return values


def verify(chen=None):
    """With no original workbook, check the logical output and trees, not trait values."""
    for folder in (INPUT,RESULTS):
        for file in json.loads((folder/"manifest.json").read_text()):
            source(folder,file)
    material=load(chen) if chen else None
    spaces={tag:s for tag,case,s,v in products()}
    examples=choices()
    counts=Counter()
    refs=Counter()
    used=set()
    outcomes={}
    observed={}
    for r in read("spectrum"):
        params=condition(r)
        space=spaces[params[:3]]
        key=r["witness"]
        item=params[:3],key
        if item not in used:
            choice,expected=examples[key]
            ensure(witness(space,choice)==(key,expected),"tree or placement differs")
            used.add(item)
        counts[params]+=int(r["placements"])
        ensure(int(r["placements"])>0 and Fraction(r["fraction"])==Fraction(int(r["placements"]),space.count),
               "bad structural proportion")
        if material:
            layer,t,root,cost=r["layer"],r["treatment"],r["root"],r["cost"]
            slot=(item,t)
            if slot not in outcomes:
                obs=observations(material["g28_"+layer],t)
                tree=space.realize(examples[key][0])
                outcomes[slot]=frontiers(shape(tree,obs))
            n,v=optimum(outcomes[slot],root,cost)
            ensure(n==int(r["score"]) and compact(v)==r["optima"],"witness score differs")
        refs[tuple(r[k] for k in ("panel","layer","policy","treatment","root","cost","score","optima","placements"))]+=1
    expected=Counter({(*tag,t,r,c):s.count for tag,s in spaces.items() for t in TREATMENTS for r in ROOTS for c in RATES})
    check=Counter(tuple(x.values()) for x in rows(HOME/"independent/results/full.tsv.gz"))
    ensure(counts==expected and {k[1] for k in used}==examples.keys() and refs==check and len(refs)==sum(refs.values()),
           "distribution, independent replay or witness coverage differs")
    return dict(version=VERSION,studies=len(spaces),conditions=len(counts),outcomes=len(refs),
                distinct_witnesses=len(examples),original_trait_rescored=bool(chen))


def query(layer="strict",panel="g40",treatment="native",root="0",cost="1:1",example=None):
    ensure(layer in STRATEGY and panel in PANELS and treatment in TREATMENTS and root in ROOTS and cost in RATES,
           "invalid model")
    key=panel,layer,STRATEGY[layer],treatment,root,cost
    data={"version":VERSION}
    for tag,case,s,view in products():
        if tag==key[:3]:
            data["placement_domain"]=case
            data["unique_only"]={k:view.info[k] for k in ("units","records","mrca","outside_count","boundary","groups")}
    for name in ("limits","controls"):
        data[name],=(r for r in read(name) if condition(r)==key)
    data["coverage"],=(r for r in read("coverage") if tuple(r[k] for k in ("panel","layer","policy","treatment"))==key[:4])
    data["distribution"]=[{k:r[k] for k in ("score","optima","placements","fraction","witness")}
                         for r in read("spectrum") if condition(r)==key]
    if example:
        ensure(example in {r["witness"] for r in data["distribution"]},"example from another condition")
        data["example"]=choices()[example][1]
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",choices=tuple(STRATEGY),nargs="?",default="strict")
    p.add_argument("--panel",choices=PANELS,default="g40")
    p.add_argument("--treatment",choices=TREATMENTS,default="native")
    p.add_argument("--root",choices=ROOTS,default="0")
    p.add_argument("--cost",choices=tuple(RATES),default="1:1")
    p.add_argument("--example")
    p.add_argument("--verify",action="store_true")
    p.add_argument("--chen",type=Path,help="also rescore every example during --verify")
    a=p.parse_args()
    if a.chen and not a.verify:
        p.error("--chen is only used for verification")
    try:
        print(dump(verify(a.chen) if a.verify else query(a.layer,a.panel,a.treatment,a.root,a.cost,a.example)))
    except ValueError as err:
        p.error(str(err))
