"""G57. Read a registered intervention and its histories or validate every stored witness."""
import argparse
import json
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .boundary_input import G28,LAYERS
from .character import RATES,ROOTS,compact,frontiers,optimum
from .early_decisions import source
from .histories import load
from .placement_dp import shape
from .placement_results import PRIMARY,TREATMENTS,observations
from .reference_histories import HOME,INPUT,RESULTS,VERSION,bundle,distinguish,baseline
from .reference_scores import SCORES as G54
from .systematics import dump,ensure,rows


def read(folder,key):
    return rows(source(folder,key+".tsv.gz"))


def select_anchor(key):
    if not key:return "",{}
    for r in read(G28,"units"):
        records=r["records"].split(",")
        if key==r["unit"] or key in records:
            ensure(r["anchor"],"expected a G10 reference, not a supplementary record")
            return r["unit"],dict(kew=r["anchor"],records=records)
    raise ValueError("unknown G28 unit or record")


def examples():
    out={}
    for r in read(RESULTS,"examples"):
        key=r["id"]
        ensure(key not in out and "x57-"+sha256(r["assignment"].encode()).hexdigest()[:20]==key,"ambiguous example")
        parts=[p.split("/") for p in r["assignment"].split(",")]
        owners=dict(parts)
        ensure(len(owners)==len(parts)==48,"ambiguous placement")
        out[key]=owners
    return out


def scenario(r):
    return tuple(r[k] for k in ("layer","representative","mode","treatment","root","cost"))


def outcome(r):
    return int(r["score"]),r["optima"]


def compare(folder,name,fields=None):
    table=list(read(folder,name))
    header=tuple(table[0].keys()) if not fields else tuple(fields)
    def item(r):return tuple(r[h] for h in header)
    left=Counter(map(item,table))
    other=Counter(map(item,rows(HOME/"independent"/(name+".tsv.gz"))))
    ensure(left==other and max(left.values())==1,"independent summary differs "+name)
    return table


def verify(chen=None):
    for folder in (INPUT,RESULTS):
        for f in json.loads((folder/"manifest.json").read_text()): source(folder,f)
    material=load(chen) if chen else None
    cases={(l,r):(tree,parts) for l,r,tree,parts in bundle()}
    profiles={(r["layer"],r["representative"]):r for r in read(INPUT,"profiles")}
    ensure(cases.keys()==profiles.keys() and len(cases)==64,"wrong local profiles")
    people=compare(INPUT,"index")
    keys={(r["layer"],r["anchor"]) for r in people}
    refs={r["anchor"] for r in read(G54,"anchors")}|{""}
    ensure(keys=={(l,a) for l in LAYERS for a in refs} and len(keys)==len(people)==40952,"incomplete reference index")
    logical={(r["layer"],r["anchor"]):int(r["conflicts"]) for r in read(HOME.parent/"g54/results","solutions") if r["policy"]=="split"}
    totals=Counter()
    for r in people:
        k=r["layer"],r["representative"]
        conflicts=logical.pop((r["layer"],r["anchor"]))
        ensure((r["policy"],r["hard_feasible"])==(("split_deferred","0") if conflicts else ("split","1")) and
                r["placements"]==profiles[k]["placements"] and r["root_feasible"]=="1","incorrect intervention status")
        totals[k]+=1
    ensure(not logical and totals=={k:int(r["conditions"]) for k,r in profiles.items()},"incomplete intervention class")
    items=compare(RESULTS,"full")
    spectrum=defaultdict(Counter)
    original=baseline()
    unique={}
    measured={}
    for r in items:
        key=scenario(r)
        entry=outcome(r)
        ensure(entry not in spectrum[key] and int(r["placements"])>0,"repeated class")
        spectrum[key][entry]=int(r["placements"])
        if key[2]=="unique":
            ensure(key not in unique,"repeated fixed condition")
            unique[key]=entry
    changes={}
    primary={}
    for r in read(RESULTS,"changes"):
        key=scenario(r)
        layer,rep,mode,t,root,cost=key
        expected=1 if mode=="unique" else int(profiles[layer,rep]["placements"])
        hist=spectrum[key]
        label=distinguish(original[layer,mode,t,root,cost],hist)
        ensure(key not in changes and label==r["difference"] and expected==sum(hist.values())==int(r["placements"])
           and (len(hist),min(v for v,s in hist),max(v for v,s in hist))==tuple(int(r[k]) for k in ("classes","min_score","max_score")),"wrong marginal or class")
        changes[key]=label
        if (t,root,cost)==PRIMARY:
            for item,n in hist.items():primary[key,item]=(n,Fraction(n,expected),label)
    ensure(changes.keys()==spectrum.keys()=={(l,a,m,t,r,c) for l,a in cases for m in ("unique","complete")
             for t in TREATMENTS for r in ROOTS for c in RATES},"incomplete policy grid")
    for r in rows(source(RESULTS,"primary.tsv")):
        ensure(primary.pop((scenario(r),outcome(r)))==(int(r["placements"]),Fraction(r["share"]),r["difference"]),"mislabelled primary")
    ensure(not primary,"omitted primary result")
    if material:
        measured={(l,t):observations(material["g28_"+l],t) for l in LAYERS for t in TREATMENTS}
    stored=examples()
    used=set()
    expected={(k,v) for k,values in spectrum.items() if k[2]=="complete" for v in values}
    # An assignment determines the entire tree given its fixed layer. Every
    # reference profile uses precisely the same fixed tree and block identities.
    scores={}
    def rescore(key,item,name,tree):
        layer,rep,mode,t,root,cost=key
        slot=(layer,mode,name,t)
        if slot not in scores:scores[slot]=frontiers(shape(tree(),measured[layer,t]))
        value,ops=optimum(scores[slot],root,cost)
        ensure(item==(value,compact(ops)),("witness score",key,item))
    if material:
        for k,v in unique.items():
            rescore(k,v,k[1],lambda:cases[k[:2]][0])
    for r in read(RESULTS,"witnesses"):
        key=scenario(r)
        item=outcome(r)
        expected.remove((key,item))
        name=r["example"]
        used.add(name)
        opts=stored[name]
        part=int(r["part"])
        spaces=cases[key[:2]][1]
        ensure(0<=part<len(spaces),"invalid placement component")
        space=spaces[part]
        ensure(opts.keys()==space.options.keys() and all(loc in space.options[b] for b,loc in opts.items()),"impossible example")
        if material:rescore(key,item,name,lambda:space.realize(opts))
    ensure(not expected and used==stored.keys(),"incomplete examples")
    return dict(version=VERSION,interventions=len(people),profiles=len(cases),conditions=len(spectrum),results=len(items),
                placements_checked=len(items)-len(unique),examples=len(used),traits_rescored=bool(chen))


def query(anchor="",layer="strict",treatment="native",root="0",cost="1:1",example=None):
    ensure(layer in LAYERS and root in ROOTS and cost in RATES and treatment in TREATMENTS,"unknown condition")
    name,records=select_anchor(anchor)
    selection,=(r for r in read(INPUT,"index") if r["layer"]==layer and r["anchor"]==name)
    a=selection["representative"]
    def relevant(r):return (r["layer"],r["representative"])==(layer,a)
    profile,=(r for r in read(INPUT,"profiles") if relevant(r))
    def selected(r):return relevant(r) and scenario(r)[3:]==(treatment,root,cost)
    assignments={(int(r["score"]),r["optima"]):(int(r["part"]),r["example"]) for r in read(RESULTS,"witnesses") if selected(r)}
    outcomes=defaultdict(list)
    for r in read(RESULTS,"full"):
        if not selected(r):continue
        m=r["mode"]
        value,vec=outcome(r)
        n=int(r["placements"])
        total=int(selection["placements"]) if m=="complete" else 1
        item=dict(score=value,optima=vec,placements=n,share=str(Fraction(n,total)))
        if m=="complete":
            item["part"],item["example"]=assignments.pop((value,vec))
        outcomes[m].append(item)
    ensure(not assignments and set(outcomes)=={"unique","complete"},"missing outcomes")
    tags={r["mode"]:r["difference"] for r in read(RESULTS,"changes") if selected(r)}
    regions=[r for r in read(INPUT,"regions") if relevant(r)]
    interventions=[r for r in read(G54,"blocks") if r["anchor"]==name and r["layer"]==layer and (int(r["before"])^int(r["after"]))&3]
    domains=[r for r in read(INPUT,"domains") if relevant(r) and (r["gained"] or r["lost"])]
    result=dict(version=VERSION,condition=selection,reference=records,local=profile,
        treatment=treatment,root=root,cost=cost,vector_order=["root","gains","losses"],difference=tags,
        outcome=outcomes,regions=regions,placement_changes=domains,split_demand_changes=interventions,
        counts="Labeled layouts on the original 362 units. These shares are not posterior probabilities.")
    if selection["hard_feasible"]=="0":
        result["diagnostic"]="Hard constraints incompatible. Results use deferral of every conflict endpoint."
    if example:
        tree,parts=next((tree,parts) for l,r,tree,parts in bundle() if (l,r)==(layer,a))
        if example=="unique":result["tree"]=tree.newick()
        else:
            hits=[v for v in outcomes["complete"] if v["example"]==example]
            ensure(len(hits)==1,"select an example from this condition")
            result["assignment"]=examples()[example]
            result["tree"]=parts[hits[0]["part"]].realize(result["assignment"]).newick()
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference",nargs="?",default="",help="G28 anchor unit, or a member record. Omit for zero withdrawal.")
    p.add_argument("--layer",choices=LAYERS,default="strict")
    p.add_argument("--treatment",choices=TREATMENTS,default="native")
    p.add_argument("--root",choices=ROOTS,default="0")
    p.add_argument("--cost",choices=tuple(RATES),default="1:1")
    p.add_argument("--example",help="a complete x57 ID from this condition, or unique")
    p.add_argument("--verify",action="store_true")
    p.add_argument("--chen",type=Path,help="rescore every example against the local supplement")
    a=p.parse_args()
    if a.chen and not a.verify:p.error("--chen is for --verify")
    try:
        print(dump(verify(a.chen) if a.verify else query(a.reference,a.layer,a.treatment,a.root,a.cost,a.example)))
    except (KeyError,ValueError) as exc:p.error(str(exc))
