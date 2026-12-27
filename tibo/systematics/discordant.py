"""Compare observed and name-only links on identical loci and reference triples."""
from collections import Counter
from fractions import Fraction
from math import comb
from . import rows,ensure
from .transfer import FOLDER,TYPES,PANELS


def plans(src=FOLDER):
    controls=list(rows(src/"controls.tsv"))
    keys={(r["kew"],r["nuclear"]):r for r in controls}
    by={(s,r[s]):r for r in rows(src/"contrast.tsv") if r["kind"]=="name_only" for s in ("kew","nuclear")}
    for record in rows(src/"removed.tsv"):
        a=keys[record["kew"],record["nuclear"]]
        ensure(a["k_unit"]==a["z_unit"] and all(a[k]==v for k,v in record.items()),"invalid control identity")
        for side in ("kew","nuclear"):
            b=by.get((side,a[side]))
            if b:
                ensure((a["kew"]==b["kew"])+(a["nuclear"]==b["nuclear"])==1,"a unique substitution required")
                yield dict(id="link"+a["pair"]+"-"+side,control=a["pair"],contrast=b["pair"],
                           fixed=side,unit=a["k_unit"],kew=a["kew"],nuclear=a["nuclear"],first=a["k_name"],
                           second=a["z_name"],new_kew=b["kew"],new_nuclear=b["nuclear"],
                           new_name=b["k_name"] if side=="nuclear" else b["z_name"]),a,b


def display(v):
    return f"{float(v):.12f}" if v is not None else ""


def reduction(items):
    values=[]
    totals=Counter()
    missing=Counter()
    for r in items:
        if r["status"]!="observed":
            missing.update([r["status"]])
            continue
        denom=comb(int(r["references"]),3)
        ensure(denom>0,"empty contrast observation")
        for side in ("linked","named"):
            t=[int(r[side+"_"+k]) for k in TYPES]
            ensure(min(t)>=0 and sum(t)==denom,"unbalanced paired denominator")
            totals.update({side+"_"+k:v for k,v in zip(TYPES,t)})
        totals["opportunities"]+=denom
        values.append(Fraction(int(r["linked_same"])-int(r["named_same"]),denom))
    n=len(values)
    total=sum(values)
    mean=total/n if n else None
    minimum=(total-max(values))/(n-1) if n>1 else None
    maximum=(total-min(values))/(n-1) if n>1 else None
    pooled=Fraction(totals["linked_same"]-totals["named_same"],totals["opportunities"]) if n else None
    grade=("no_comparison" if not n else "one_locus" if n==1 else
           "registered" if min(minimum,pooled)>0 else "accepted_name" if max(maximum,pooled)<0 else "unstable")
    def resolved(label):
        x,y=totals[label+"_same"],totals[label+"_conflict"]
        return display(Fraction(x,x+y)) if x+y else ""
    return dict(loci=n,positive=sum(x>0 for x in values),zero=values.count(0),negative=sum(x<0 for x in values),
               missing=missing["missing"],insufficient=missing["insufficient"],opportunities=totals["opportunities"],
               pooled=display(pooled),mean=display(mean),low=display(minimum),high=display(maximum),
               registered_resolved=resolved("linked"),name_resolved=resolved("named"),verdict=grade)


def audit(folder=FOLDER):
    prior=folder/"substitutions"
    checks=[]
    items=list(plans(folder))
    meta={r["id"]:r for r in rows(prior/"registry.tsv")}
    ensure(len(items)==len(meta)==10 and meta=={r["id"]:r for r,a,b in items},"incorrect substitution inventory")
    conclusions={}
    for panel in ("z24",*sorted(set(PANELS)-{"z24"})):
        genes=list(rows(folder/"contrast"/panel/"markers.tsv"))
        table={k:[] for k in meta}
        data=iter(rows(prior/(panel+".tsv")))
        for g in genes:
            for key in meta:
                r=next(data)
                ensure((r["locus"],r["id"],r["references"])==(g["locus"],key,g["controls"]),"contrast drift")
                flags=[r[k] for k in ("fixed","original","alternate")]
                ensure(set(flags)<={"1","0"} and r["status"]==("missing" if "0" in flags else
                       "insufficient" if int(r["references"])<3 else "observed"),"invalid contrast observation")
                if r["status"]!="observed":
                    ensure(all(not r[m+"_"+s] for m in ("linked","named") for s in TYPES),"missing result was scored")
                table[key].append(r)
        ensure(next(data,None) is None and len(genes)==353,"wrong contrast coverage")
        for k,data in table.items():
            result=dict(id=k,panel=panel,**reduction(data))
            checks.append(result)
            conclusions.setdefault(k,set()).add(result["verdict"])
    for result in checks:
        values=conclusions[result["id"]]
        result["across_treatments"]=result["verdict"] if len(values)==1 and values<={"registered","accepted_name"} else ""
    return meta,checks
