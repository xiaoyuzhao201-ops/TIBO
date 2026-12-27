"""Do not average discordant support estimates or treat an unavailable score as zero."""
from collections import Counter
from . import dump,tsv,ensure


def methods(c):
    t=c.trees["kew4"]
    decisions={r["node"]:r for r in c.decisions}
    comparable=Counter()
    extremes=[]
    screening=[]
    for k in t.pre:
        if k==t.root or not t.children[k]:
            continue
        r=t.records[k]
        a,b=r["wastral"],r["pp1"]
        if not (a and b):
            comparable["both_missing" if not (a or b) else "one_missing"]+=1
            continue
        comparable["both"]+=1
        if float(a)>=0.95 and float(b)<=0.05:
            way="weighted_high"
        elif float(b)>=0.95 and float(a)<=0.05:
            way="other_high"
        else:
            continue
        comparable[way]+=1
        tips=t.descendants(k)
        sub=c.samples["kew4"]
        extremes.append(dict(id=k,tibo_id=c.identifiers[k],tips=len(tips),category=way,
            first=sub[tips[0]]["scientific_name"],last=sub[tips[-1]]["scientific_name"],
            decision=decisions[k]["decision"],
            **{k:r[k] for k in ("wastral","astral_iv","pp1","q1","q2","q3","support_flag")}))
    kept=c.majority-c.blocked
    comparable["missing_weighted_retained"]=sum(not t.records[k]["wastral"] for k in kept if k!=t.root and t.children[k])
    for threshold in (0.5,0.8,0.9,0.95,0.99):
        for unknown in ("hold","retain"):
            for measure in ("pp1","wastral","both"):
                def show(r):
                    fields=["pp1","wastral"] if measure=="both" else [measure]
                    return all((float(r[k])>=threshold if r[k] else unknown=="retain") for k in fields)
                n=sum(show(t.records[k]) for k in kept if k!=t.root and t.children[k])
                screening.append(dict(measure=measure,floor=threshold,missing=unknown,internal=n))
    ensure(comparable["both"]+comparable["one_missing"]+comparable["both_missing"]==len(t.pre)-len(t.tips)-1,
           "comparable branch accounting")
    yield "method-discordance.tsv",tsv(extremes)
    yield "method-sensitivity.tsv",tsv(screening)
    yield "method-counts.json",dump({k:comparable[k] for k in (
        "both","one_missing","both_missing","weighted_high","other_high","missing_weighted_retained")})
