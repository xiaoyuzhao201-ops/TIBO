"""G55. Complementary G10 anchor trials with and without earlier screening."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path

from .anchor_background import Background,HOME,COUNTS,SCORES,VERSION
from .anchor_results import RESULTS as G50,readout,expand,require_independent,VIEWS_USED,COUNTS_USED
from .benchmark import deliver
from .boundary_input import SOURCES,LAYERS
from .early_decisions import source
from .systematics import dump,ensure,rows,tsv

RESULTS=HOME/"results"


def compare(r,view,status):
    a,b,split=VIEWS_USED[view]
    def result(prefix):
        v=r[prefix+"_vote"]
        if split and not (v==r[prefix+"_half0"]==r[prefix+"_half1"]):return "-"
        return v
    return (r["panel"],r["node"],r["unit"],r["tip"],r["arm"],"paired" if a=="co" else "own",
            "split" if split else "full",status,result(a),result(b),r[a+"_n"],r[b+"_n"])


def effective(roles,registered):
    return {"L":roles["L"],"R":roles["R"],"C":roles["C"],"D":registered-roles["L"]-roles["R"]-roles["C"]}


def limitation(counts,arm):
    left=counts["L"]-int(arm=="L")
    right=counts["R"]-int(arm=="R")
    sister=counts["C"]-int(arm=="C")
    rest=counts["D"]-int(arm=="D")
    ensure(min(left,right,sister,rest)>=0,"missing arm")
    def code(values):
        return "empty" if min(values)==0 else "single" if min(values)==1 else "multiple"
    return code((left+right,sister,rest)),code((left,right,sister))


def compute():
    hashes=require_independent(HOME,COUNTS,SCORES)
    d=Background()
    scope={n:"other_kept" if any(n in d.kept[l] for l in LAYERS) else "filtered" for n in d.candidates}
    position={}
    totals=defaultdict(Counter)
    groups=defaultdict(Counter)
    coverage=defaultdict(Counter)
    trials=defaultdict(set)
    sources=defaultdict(set)
    count=Counter()
    out=defaultdict(list)
    check={tuple(r.values()) for r in rows(HOME/"independent/adverse.tsv.gz")}
    expected=len(check)
    for n in d.candidates:
        status={"kept_"+l:int(n in d.kept[l]) for l in LAYERS}
        status.update({l+"_g28":d.claims[l][n].status if n in d.claims[l] else "not_tested" for l in LAYERS})
        position[n]=status
    seen=set()
    for r in rows(source(SCORES,"profiles.tsv.gz")):
        n,p,u,arm,src=(r[f] for f in ("node","panel","unit","arm","source"))
        selection=scope[n]
        ensure((n,p,u) not in seen and d.roles[n,p][u]==arm and d.anchor[u]==r["anchor"] and
               d.groups[n,p][u]==(r["record"],int(r["tip"])),"different background challenge")
        seen.add((n,p,u))
        count[p]+=1
        if (n,p) not in coverage:
            coverage[n,p]=effective(Counter(d.roles[n,p].values()),len(d.registered[SOURCES[p][0]]))
        limits=coverage[n,p]
        outer,inner=limitation(limits,arm)
        for view in VIEWS_USED:
            flags,o,i=readout(r,view)
            marks=totals[n,p,view]
            marks.update(flags)
            trials[selection,view,"all"].add(u)
            groups[selection,view,p,arm,src,outer,inner].update(flags)
            if flags[2] in ("opposite","conflict"):
                key=compare(r,view,flags[2])
                ensure(key in check,"independent direction differs")
                check.remove(key)
                marks["adverse"]+=1
                trials[selection,view,"adverse"].add(u)
                sources[selection,view].add((p,u))
            if flags[2] in ("opposite","conflict") or "side_other" in flags:
                out["exceptions"].append(dict(node=n,panel=p,view=view,unit=u,record=r["record"],tip=r["tip"],
                    anchor=r["anchor"],arm=arm,source=src,scope=selection,**position[n],O=o,I=i,
                    status=flags[2],side_change=int("side_other" in flags),outer=outer,inner=inner))
    ensure(not check and count=={p:v["pairs"] for p,v in d.panel_stats.items()},"missing background judgments")
    for (s,v,p,a,src,o,i),tally in sorted(groups.items()):
        out["strata"].append(dict(scope=s,view=v,panel=p,arm=a,source=src,outer_pool=o,inner_pool=i,**expand(tally)))
    for n,s in scope.items():
        for p in SOURCES:
            for v in VIEWS_USED:
                record=totals[n,p,v]
                ensure(record["trials"]==len(d.groups[n,p]),"wrong number of entries")
                out["nodes"].append(dict(node=n,panel=p,view=v,scope=s,**position[n],**expand(record)))
    previous={(r["view"],r["panel"]):r for r in rows(source(G50,"summary.tsv")) if r["scope"]=="all"}
    previous_units={r["unit"] for r in rows(source(G50,"units.tsv.gz"))}
    for v in VIEWS_USED:
        for p in (*SOURCES,"all"):
            for s in ("other_kept","filtered"):
                values=Counter()
                present=Counter()
                selected=[n for n in scope if scope[n]==s]
                for n in selected:
                    c=Counter()
                    for q in SOURCES if p=="all" else (p,):c.update(totals[n,q,v])
                    values.update(c)
                    present.update(c.keys())
                extended={"nodes_"+k:present[k] for k in COUNTS_USED}
                out["overview.tsv"].append(dict(scope=s,view=v,panel=p,targets=len(selected),**expand(values),
                       **extended,nodes_adverse=present["adverse"],units=len(trials[s,v,"all"]) if p=="all" else "",
                       adverse_units=len(trials[s,v,"adverse"]) if p=="all" else "",adverse_records=len(sources[s,v]) if p=="all" else ""))
            old=previous[v,p]
            ensure(int(old["opposite"])==int(old["conflict"])==0 and len(d.focal)==int(old["targets"]),"G50 no longer matches")
            out["overview.tsv"].append({**old,"scope":"g50","nodes_adverse":0,"units":len(previous_units) if p=="all" else "","adverse_units":0,"adverse_records":0})
    meta=dict(version=VERSION,verified=hashes,targets=dict(Counter(scope.values())),earlier=len(d.focal),rows=len(seen),adverse=expected)
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(meta)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    print(deliver(a.out or RESULTS,compute(),a.out is None))
