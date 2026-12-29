"""G57. Distinguish trees of globally unique groups from admissible complete leaf placements."""
import argparse
from collections import Counter,defaultdict
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import FOCUS
from .character import RATES,ROOTS,compact,frontiers,optimum
from .early_decisions import source
from .histories import load
from .placement_dp import score,shape
from .placement_input import products
from .placement_results import PRIMARY,RESULTS as BASE,TREATMENTS,observations
from .reference_spaces import HOME,INPUT,VERSION
from .registry import hierarchy
from .systematics import dump,ensure,rows,tsv
from .systematics.tree import Index

RESULTS=HOME/"results"


def bundle():
    templates={t[1]:s for t,r,s,view in products() if t[0]=="g40"}
    groups=defaultdict(dict)
    parents=defaultdict(dict)
    for r in rows(source(INPUT,"clades.tsv.gz")):
        k=r["layer"],r["representative"]
        n=r["node"]
        groups[k][n]=frozenset(r["units"].split(","))
        parents[k][n]=r["parent"]
    bodies={(r["layer"],r["representative"]):r["newick"] for r in rows(source(INPUT,"trees.tsv.gz"))}
    places=defaultdict(dict)
    for r in rows(source(INPUT,"domains.tsv.gz")):
        k=r["layer"],r["representative"],int(r["part"])
        ensure(r["block"] not in places[k],"repeated placement block")
        places[k][r["block"]]=tuple(r["owners"].split(","))
    regions=defaultdict(list)
    for row in rows(source(INPUT,"regions.tsv.gz")):
        l,rep,j=row["layer"],row["representative"],int(row["part"])
        region=replace(templates[l],options=places.pop((l,rep,j)))
        region.check()
        group=regions[l,rep]
        ensure(j==len(group) and region.count==int(row["placements"]),"different region size")
        for other in group:
            ensure(any(set(v).isdisjoint(other.options[b]) for b,v in region.options.items()),"overlapping subsets")
        group.append(region)
    for row in rows(source(INPUT,"profiles.tsv.gz")):
        key=row["layer"],row["representative"]
        clades=groups.pop(key)
        tips=templates[key[0]].check()
        ensure(clades.pop(FOCUS)==tips,"different core")
        tree=Index(hierarchy(FOCUS,tips,clades))
        ensure(tree.newick()==bodies.pop(key) and all(tree.parent[n]==p for n,p in parents.pop(key).items()),"different induced tree")
        parts=regions.pop(key)
        ensure(len(parts)==int(row["parts"]) and sum(s.count for s in parts)==int(row["placements"]),"wrong decomposition")
        yield *key,tree,parts
    ensure(not (bodies or groups or places or regions or parents),"unused profile")


def baseline():
    result=defaultdict(Counter)
    for r in rows(source(BASE,"spectrum.tsv.gz")):
        if r["panel"]=="g40":
            result[r["layer"],"complete",r["treatment"],r["root"],r["cost"]][int(r["score"]),r["optima"]]+=int(r["placements"])
    for r in rows(source(BASE,"controls.tsv.gz")):
        if r["panel"]=="g40":
            result[r["layer"],"unique",r["treatment"],r["root"],r["cost"]][int(r["unique_score"]),r["unique_optima"]]=1
    return result


def distinguish(base,current):
    if base.keys()!=current.keys():return "optima"
    if any(base[k]*sum(current.values())!=current[k]*sum(base.values()) for k in base):return "multiplicity"
    return "placements" if base!=current else "same"


def joint(parts,obs,cost,cache):
    """Reuse only solutions whose measured rows and possible parents agree exactly.

    Unobserved blocks remain in the cardinality. They are placed at their
    first available parent in witnesses for the current component.
    """
    result={r:Counter() for r in ROOTS}
    winners={}
    for j,s in enumerate(parts):
        observed={b for b,units in s.blocks.items() if set(units)&obs.keys()}
        key=s.root,tuple(s.parent.items()),tuple(s.anchors.items()),tuple(sorted(obs.items())),tuple((b,s.blocks[b],v) for b,v in s.options.items() if b in observed),cost
        if key not in cache:
            dist,examples,stats=score(s,obs,cost)
            neutral=stats["neutral_factor"]
            cache[key]=dist,examples,neutral
        dist,examples,neutral=cache[key]
        hidden=1
        for b,loc in s.options.items():
            if b not in observed:hidden*=len(loc)
        for root,entries in dist.items():
            for (val,vec),(number,z) in entries.items():
                item=(val,compact(vec))
                ensure(number%neutral==0,"fractional number of observed assignments")
                result[root][item]+=(number//neutral)*hidden
                if (root,item) not in winners:
                    witness={b:examples[z][b] if b in observed else loc[0] for b,loc in s.options.items()}
                    obj=s.realize(witness)
                    ensure(optimum(frontiers(shape(obj,obs)),root,cost)==(val,vec),"wrong witness")
                    winners[root,item]=j,",".join(k+"/"+v for k,v in sorted(witness.items()))
    ensure(all(sum(c.values())==sum(s.count for s in parts) for c in result.values()),"incomplete spectrum")
    return result,winners


def compute(chen):
    original=load(chen)
    old=baseline()
    out=defaultdict(list)
    cache={}
    cases=list(bundle())
    witnesses={}
    profiles=Counter()
    for t in TREATMENTS:
        for l,a,tree,parts in cases:
            obs=observations(original["g28_"+l],t)
            fixed=frontiers(shape(tree,obs))
            for cost in RATES:
                spectrum,examples=joint(parts,obs,cost,cache)
                for root in ROOTS:
                    val,vec=optimum(fixed,root,cost)
                    test=t,root,cost
                    for mode,hist in (("unique",Counter({(val,compact(vec)):1})),("complete",spectrum[root])):
                        head=dict(layer=l,representative=a,mode=mode,treatment=t,root=root,cost=cost)
                        n=sum(hist.values())
                        reference=old[(l,mode,*test)]
                        ensure(a or hist==reference,"G42 spectrum differs")
                        comparison=distinguish(reference,hist)
                        profiles[l,mode,comparison]+=1
                        out["changes"].append(dict(**head,difference=comparison,classes=len(hist),min_score=min(c for c,v in hist),
                                     max_score=max(c for c,v in hist),placements=n))
                        for (value,label),count in sorted(hist.items()):
                            entry=dict(**head,score=value,optima=label,placements=count)
                            out["full"].append(entry)
                            if test==PRIMARY:
                                out["primary.tsv"].append({**entry,"share":str(Fraction(count,n)),"difference":comparison})
                            if mode=="complete":
                                j,body=examples[root,(value,label)]
                                sig="x57-"+sha256(body.encode()).hexdigest()[:20]
                                ensure(witnesses.setdefault(sig,body)==body,"witness hash collision")
                                out["witnesses"].append(dict(**head,score=value,optima=label,part=j,example=sig))
        print(t,len(cache),len(out["full"]),len(witnesses),flush=True)
    out["examples"]=[dict(id=k,assignment=v) for k,v in sorted(witnesses.items())]
    out["summary.tsv"]=[dict(layer=l,mode=m,difference=c,profiles=n) for (l,m,c),n in sorted(profiles.items())]
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(dict(version=VERSION,rows={k:len(v) for k,v in out.items()}))}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    p.add_argument("--chen",type=Path,required=True)
    a=p.parse_args()
    print(deliver(a.out or RESULTS,compute(a.chen),a.out is None))
