"""G48. All positive gain/loss cost ratios for each admissible placement distribution."""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .character import ROOTS,RATES,compact,optimum,regimes,roots
from .choice_frontiers import resolve
from .choice_positions import VERSION,HOME,OUTPUT
from .early_decisions import source
from .histories import load
from .placement_input import products
from .placement_results import TREATMENTS,RESULTS as G42,observations
from .systematics import dump,ensure,rows

RESULTS=HOME/"results"


def encode(front):
    return dict(front0=compact(front[0]),front1=compact(front[1]))


def decode(text):
    return tuple(tuple(map(int,p.split(","))) for p in text.split("|"))


def parse(row):
    return decode(row["front0"]),decode(row["front1"])


def evaluate(front,root,r):
    ensure(r>0,"the cost ratio must be strictly positive")
    values=[(r*g+l,(k,g,l)) for k in roots(root) for g,l in front[k]]
    score=min(n for n,v in values)
    return score,tuple(sorted(v for n,v in values if n==score))


@lru_cache(maxsize=16384)
def locations(front,root):
    """Complete supported line intervals. Preserve single-breakpoint ties."""
    return tuple((k,g,l,Fraction(a),None if b=="inf" else Fraction(b)) for k,g,l,a,b in regimes(front,root))


def sweep(points):
    """Positive open intervals and separate closed singleton crossings."""
    prev=Fraction()
    for p in sorted(points):
        ensure(p>prev,"bad breakpoint order")
        yield prev,p,(prev+p)/2,False
        yield p,p,p,True
        prev=p
    yield prev,None,prev+1,False


def applies(r,a,b):
    return a<=r and (b is None or r<=b)


def phases(fronts,root):
    points=set()
    lines=Counter()
    for front,count in fronts.items():
        intervals=locations(front,root)
        ensure(intervals,"no support interval")
        for k,g,l,a,b in intervals:
            if g==1:
                lines[front,a,b]=count
            if a>0:
                points.add(a)
            if b is not None:
                points.add(b)
    all_n=sum(fronts.values())
    work=[]
    for left,right,r,point in sweep(points):
        valid={f for f,a,b in lines if applies(r,a,b)}
        count=sum(fronts[f] for f in valid)
        work.append((left,right,point,count))
    n=[a for a,b,t,c in work if c]
    m=[a for a,b,t,c in work if c==all_n]
    return dict(breakpoints=",".join(map(str,sorted(points))),first_any=str(min(n)) if n else "none",
                first_all=str(min(m)) if m else "none",one_at_equal=sum(fronts[f] for f,a,b in lines if applies(1,a,b)) if root!="free"
                else sum(fronts[f] for f in {f for f,a,b in lines if applies(1,a,b)})),work


def checked_intervals(table):
    for f in sorted(table):
        for root in ROOTS:
            intervals=locations(f,root)
            points={k for *_,a,b in intervals for k in (a,b) if k and k>0}
            for left,right,probe,closed in sweep(points):
                optimum_set=evaluate(f,root,probe)[1]
                displayed=tuple(sorted((k,g,l) for k,g,l,a,b in intervals if applies(probe,a,b)))
                ensure(displayed==optimum_set,"missed interval or boundary tie")
            for k,g,l,a,b in intervals:
                yield dict(**encode(f),root=root,state=k,gains=g,losses=l,lower=str(a),upper=str(b) if b is not None else "inf")


def experiment(chen):
    original=load(chen)
    references=defaultdict(Counter)
    for r in rows(source(G42,"spectrum.tsv.gz")):
        references[r["panel"],r["layer"],r["treatment"],r["root"],r["cost"]][int(r["score"]),r["optima"]]+=int(r["placements"])
    spaces={(t[0],t[1]):s for t,r,s,v in products()}
    out=defaultdict(list)
    examples={}
    fronts=set()
    computed={}
    totals=defaultdict(dict)
    cost_histograms=defaultdict(dict)
    for r in rows(source(OUTPUT,"domains.tsv.gz")):
        panel,layer,domain,block=r["panel"],r["layer"],r["domain"],r["block"]
        if not int(r["n"]):
            ensure(domain=="gap" and not int(r["placements"]),"unaccounted empty subset")
            continue
        space=spaces[panel,layer]
        owners=tuple(r["owners"].split(","))
        for t in TREATMENTS:
            obs=observations(original["g28_"+layer],t)
            key=space.geometry(),tuple(sorted(obs.items())),block,owners
            if key not in computed:
                computed[key]=resolve(space,obs,block,owners)
            classes=computed[key]
            hist=Counter({f:k for f,(k,choice) in classes.items()})
            totals[panel,layer,t][domain]=hist
            ensure(sum(hist.values())==int(r["placements"]),"wrong placement total")
            base=dict(panel=panel,layer=layer,domain=domain,treatment=t)
            for f,(amount,choice) in sorted(classes.items()):
                fronts.add(f)
                text=",".join(k+"/"+v for k,v in sorted(choice.items()))
                which="x48-"+sha256(text.encode()).hexdigest()[:20]
                ensure(examples.setdefault(which,text)==text,"placement hash collision")
                out["frontiers"].append(dict(**base,**encode(f),placements=amount))
                out["witnesses"].append(dict(**base,**encode(f),example=which))
            for root in ROOTS:
                context=base|{"root":root}
                summary,span=phases(hist,root)
                out["thresholds"].append(dict(**context,placements=sum(hist.values()),classes=len(hist),**summary))
                for a,b,closed,k in span:
                    out["one_gain"].append(dict(**context,lower=str(a),upper=str(b) if b is not None else "inf",
                                               point=int(closed),placements=k))
                for cost in RATES:
                    values=Counter()
                    for f,number in hist.items():
                        n,vectors=optimum(f,root,cost)
                        values[n,compact(vectors)]+=number
                    ref=panel,layer,t,root,cost
                    if domain=="deferred":
                        ensure(values==references[ref],"different from the G42 spectrum")
                    cost_histograms[ref][domain]=values
                    for (value,words),number in sorted(values.items()):
                        out["spectrum"].append(dict(**context,cost=cost,score=value,optima=words,placements=number))
        print(panel,layer,domain,len(examples),flush=True)
    ensure(references.keys()==cost_histograms.keys(),"missing G42 condition")
    for key,entries in totals.items():
        base=entries["deferred"]
        ensure(base==entries["maximal_union"]+entries.get("gap",Counter()),"missing residual sets")
        ensure(entries["maximum_union"]<=entries["maximal_union"],"largest selection not represented")
    for (panel,layer,t,root,cost),variants in cost_histograms.items():
        whole=variants["deferred"]
        for domain,group in variants.items():
            if domain=="deferred":
                continue
            ensure(group<=whole,"forbidden new result")
            shared=all(group[k]*sum(whole.values())==v*sum(group.values()) for k,v in whole.items())
            out["comparison"].append(dict(panel=panel,layer=layer,domain=domain,treatment=t,root=root,cost=cost,
                       identical_classes=int(group.keys()==whole.keys()),same_proportions=int(shared)))
    out["intervals"]=list(checked_intervals(fronts))
    out["examples"]=[dict(example=k,owners=v) for k,v in sorted(examples.items())]
    meta={"version":VERSION,"curves":len(fronts),"domains":len(computed),"rows":{k:len(v) for k,v in out.items()},
          "changed_classes":sum(not r["identical_classes"] for r in out["comparison"]),
          "changed_distribution":sum(not r["same_proportions"] for r in out["comparison"])}
    return dict(out)|{"summary.json":dump(meta)}


def run(chen,out=None):
    return deliver(out or RESULTS,experiment(chen),out is None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen",type=Path,required=True)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(run(a.chen,a.out))
