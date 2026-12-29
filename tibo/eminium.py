"""G51. Conditional event distributions for a single unobserved specimen.

Only the fixed G42 slice and G48 domains are used. None of these three
treatments mutates a source label.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .boundary_input import STUDY
from .character import ROOTS, compact, roots
from .choice_frontiers import resolve
from .choice_histories import OUTPUT as DOMAINS, RESULTS as G48, checked_intervals, encode,evaluate,locations,parse,phases,sweep
from .early_decisions import source
from .histories import load
from .placement_input import products
from .placement_results import observations
from .systematics import dump,ensure,rows,tsv

VERSION='g20261227.51'
HOME=STUDY/'g51'
RESULTS=HOME/'results'
BLOCK="b49855e3ed099d2c17476"
UNIT="tbubbdab3d5f01568cf441b"
RECORD="tbm002004"
LABELS={"unknown":None,"zero":0,"one":1}
TRAITS=("native","submerged")


def single(space,old,trait,label):
    ensure(space.blocks[BLOCK]==(UNIT,) and old.records[UNIT]=={RECORD},"different registration")
    obs=observations(old,trait).copy()
    ensure(UNIT not in obs,"target already observed")
    if LABELS[label] is not None: obs[UNIT]=LABELS[label]
    return obs


def by_owner(chen,spaces):
    original=load(chen)
    seen={}
    groups={}
    for (panel,layer),space in spaces.items():
        for trait in TRAITS:
            for label in LABELS:
                obs=single(space,original["g28_"+layer],trait,label)
                for n in space.options[BLOCK]:
                    key=space.geometry(),tuple(sorted(obs.items())),n
                    if key not in seen:
                        entries=resolve(space,obs,BLOCK,(n,))
                        ensure(all(assignment[BLOCK]==n for count,assignment in entries.values()),"owner mismatch")
                        seen[key]=Counter({front:count for front,(count,_) in entries.items()})
                    groups[panel,layer,trait,label,n]=seen[key]
        print(panel,layer,"distinct fixed-owner problems",len(seen),flush=True)
    return groups


def serialize(groups):
    for (p,l,t,k,n),hist in sorted(groups.items()):
        for f,count in sorted(hist.items()):
            yield dict(panel=p,layer=l,treatment=t,label=k,owner=n,**encode(f),placements=count)


def restore(records):
    result=defaultdict(Counter)
    for r in records:
        k=tuple(r[field] for field in ("panel","layer","treatment","label","owner"))
        f=parse(r)
        ensure(f not in result[k] and int(r["placements"])>0,"repeated or empty distribution")
        result[k][f]=int(r["placements"])
    return result


def pick(space,r):
    owners=space.options[BLOCK]
    if not int(r["n"]):
        ensure(not r["owners"] and r["domain"]=="gap" and not int(r["placements"]),"invalid empty domain")
        return ()
    if not r["block"]:
        ensure(int(r["n"])==1 and r["owners"]=="*","changed unconstrained scope")
        return owners
    subset=tuple(r["owners"].split(",")) if int(r["n"]) else ()
    ensure(r["block"]==BLOCK and len(subset)==len(set(subset))==int(r["n"]) and set(subset)<=set(owners),
           "unregistered subset")
    return subset


def scope(spaces,groups):
    reference=defaultdict(Counter)
    for r in rows(source(G48,"frontiers.tsv.gz")):
        if r["treatment"] in TRAITS:
            k=r["panel"],r["layer"],r["treatment"],r["domain"]
            f=parse(r)
            ensure(f not in reference[k],"duplicate reference")
            reference[k][f]=int(r["placements"])
    result={}
    for r in rows(source(DOMAINS,"domains.tsv.gz")):
        p,l,d=r["panel"],r["layer"],r["domain"]
        owners=pick(spaces[p,l],r)
        if not owners:
            ensure(d=="gap" and not int(r["placements"]),"empty subset")
            continue
        for t in TRAITS:
            if (p,l,t,d) not in reference: raise ValueError("incomplete G48 domain")
            for k in LABELS:
                hist=Counter()
                for n in owners: hist.update(groups[p,l,t,k,n])
                ensure(sum(hist.values())==int(r["placements"]),"incomplete domain")
                if k=="unknown": ensure(hist==reference.pop((p,l,t,d)),"different unknown distribution")
                result[p,l,t,k,d]=hist
    ensure(not reference,"unmatched G48 data")
    return result


def canonical(hist):
    denom=sum(hist.values())
    ensure(denom>0,"empty distribution")
    return tuple((f,Fraction(c,denom)) for f,c in sorted(hist.items()))


def signature(hist):
    return sha256(repr(canonical(hist)).encode()).hexdigest()


@lru_cache(maxsize=131072)
def decision(f,root,r):
    """Compare numerator scores only. Ties include distinct optimal root states."""
    a,b=r.numerator,r.denominator
    pairs=[(a*i+b*j,(k,i,j)) for k in roots(root) for i,j in f[k]]
    low=min(s for s,v in pairs)
    return Fraction(low,b),tuple(sorted(v for s,v in pairs if s==low))


def outcomes(hist,root,ratio):
    result=Counter()
    for f,c in hist.items(): result[decision(f,root,ratio)]+=c
    return result


def diff(a,b):
    """Compare placement-weighted distributions of full co-optimal sets, not paths."""
    if set(a)!=set(b): return "support"
    if canonical(a)!=canonical(b): return "weights"
    return "same"


def points(hist,root):
    return {x for f in hist for k,g,l,a,b in locations(f,root) for x in (a,b) if x and x>0}


def impacts(data):
    """All owner and domain comparisons against the original unresolved code."""
    grouped=defaultdict(dict)
    for (p,l,t,k,d),hist in data.items():
        grouped[p,l,t][k,d]=hist
    prior={}
    for (panel,layer,t),h in grouped.items():
        owners=sorted({d for k,d in h})
        unique={}
        signatures={}
        for key,hist in h.items():
            sig=canonical(hist)
            if sig not in unique:
                unique[sig]=len(unique),hist
            signatures[key]=unique[sig][0]
        cohort=tuple(sorted(tuple(signatures[k,d] for k in LABELS) for d in owners))
        cache_key=tuple(unique),cohort
        if cache_key in prior:
            for row in prior[cache_key]: yield dict(panel=panel,layer=layer,treatment=t,**row)
            continue
        report=prior[cache_key]=[]
        for root in ROOTS:
            all_breaks=set().union(*(points(hist,root) for i,hist in unique.values()))
            for left,right,probe,point in sweep(all_breaks):
                mapping={i:outcomes(hist,root,probe) for i,hist in unique.values()}
                status={key:mapping[i] for key,i in signatures.items()}
                for k in LABELS:
                    variants=Counter(diff(status["unknown",d],status[k,d]) for d in owners)
                    candidates={canonical(status[k,d]) for d in owners}
                    supports={frozenset(status[k,d]) for d in owners}
                    row=dict(label=k,root=root,lower=str(left),
                           upper="inf" if right is None else str(right),point=int(point),
                           compared=len(owners),same=variants["same"],different_weight=variants["weights"],
                           different_support=variants["support"],distinct_distributions=len(candidates),
                           distinct_support=len(supports))
                    report.append(row)
                    yield dict(panel=panel,layer=layer,treatment=t,**row)


def summarize(data,columns):
    for (p,l,t,k,d),hist in data.items():
        key=dict(panel=p,layer=l,treatment=t,label=k,**{columns:d})
        totals=sum(hist.values())
        for root in ROOTS:
            summary,span=phases(hist,root)
            yield "thresholds",dict(**key,root=root,placements=totals,classes=len(hist),distribution=signature(hist),**summary)
            for (score,opts),n in sorted(outcomes(hist,root,Fraction(1)).items()):
                yield "equal",dict(**key,root=root,score=str(score),optima=compact(opts),placements=n,
                                       share=str(Fraction(n,totals)))


def experiment(chen=None,*,reference=True):
    spaces={(t[0],t[1]):s for t,r,s,v in products()}
    groups=by_owner(chen,spaces) if chen else restore(rows(source(RESULTS,"frontiers.tsv.gz")))
    expected={(p,l,t,k,n) for (p,l),s in spaces.items() for t in TRAITS for k in LABELS for n in s.options[BLOCK]}
    ensure(groups.keys()==expected,"missing treatment")
    for (p,l,t,k,n),hist in groups.items():
        ensure(sum(hist.values())*len(spaces[p,l].options[BLOCK])==spaces[p,l].count,"wrong multiplicity")
        for key in hist:
            ensure(all(a and tuple(sorted(set(a)))==a and all(x[1]>y[1] for x,y in zip(a,a[1:]))
                   for a in key),"invalid frontier")
    if reference:
        alt=restore(rows(HOME/"independent/frontiers.tsv.gz"))
        ensure(alt==groups,"independent frontiers differ")
    groups=dict(sorted(groups.items()))
    domains=scope(spaces,groups)
    output=defaultdict(list)
    output["frontiers"]=list(serialize(groups))
    all_fronts={f for hist in groups.values() for f in hist}
    output["intervals"]=list(checked_intervals(all_fronts))
    for name,table in (("owner",groups),("domain",domains)):
        for kind,row in summarize(table,name):
            output[name+"_"+kind].append(row)
        output[name+"_effects"]=list(impacts(table))
    metadata=dict(version=VERSION,unit=UNIT,record=RECORD,block=BLOCK,frontiers=len(all_fronts),
                  by_owner=len(groups),by_domain=len(domains),tables={k:len(v) for k,v in output.items()})
    return {k+".tsv.gz":tsv(v) for k,v in output.items()}|{"summary.json":dump(metadata)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen",type=Path)
    parser.add_argument("--out",type=Path)
    a=parser.parse_args()
    ensure(not a.out or a.chen,"fresh output needs G29 source")
    print(deliver(a.out or RESULTS,experiment(a.chen),a.out is None))
