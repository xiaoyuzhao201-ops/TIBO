"""Time constraints on events. Keep measurement intervals out of hard bounds."""
from collections import defaultdict
from .event_ops import EventAlgebra
from .validate import ordering,require


def intervals(rep,prior,records):
    """Tight marginal bounds on a finite strict partial order of real ages.

    All dates below are Ma before present. In particular, an earlier event
    has a larger numerical age. A strict order gives an open endpoint.
    """
    groups=set(rep.values())
    direct=defaultdict(list)
    for r in records:
        direct[rep[r["subject"]]].append(r)
    output={}
    for group in sorted(groups):
        before=prior.get(group,set())
        after={v for v,parents in prior.items() if group in parents}
        lo=[(0,False,"present")]
        hi=[]
        # A successor must itself be at least as old as the present.
        if after:
            lo.append((0,True,"precedes"))
        for k in (before|after|{group}):
            for item in direct[k]:
                if "younger" in item and k not in before:
                    lo.append((item["younger"],k!=group,item["id"]))
                if "older" in item and k not in after:
                    hi.append((item["older"],k!=group,item["id"]))
        def end(values,choose):
            if not values:
                return None
            limit=choose(r[0] for r in values)
            return dict(age=limit,open=any(r[1] for r in values if r[0]==limit),
                        sources=sorted(x[2] for x in values if x[0]==limit))
        low,high=end(lo,max),end(hi,min)
        feasible=(high is None or low["age"]<high["age"] or
                  (low["age"]==high["age"] and not(low["open"] or high["open"])))
        output[group]=dict(younger=low,older=high,consistent=feasible)
    return output


def timeline(doc,tree=None,taxon=None):
    require(bool(tree)==bool(taxon),"supply both tree and taxon or neither")
    ops=EventAlgebra(doc)
    path=ops.path(tree,taxon) if tree else None
    events=ops.events
    relations=[(r["from"],r["to"],r["predicate"]) for r in doc["relations"]]
    rep,prior=ordering(events,relations)
    hard=defaultdict(list)
    for item in doc.get("temporal",[]):
        if item["subject"] in events and item["kind"] in ("bounded","minimum","maximum"):
            hard[item["method"]].append(item)
    tests={method:intervals(rep,prior,data) for method,data in hard.items()}
    report={}
    for k,e in sorted(events.items()):
        if taxon and taxon not in e["taxa"]:
            continue
        group=rep[k]
        same={x for x,v in rep.items() if v==group}
        older={x for x,v in rep.items() if v in prior.get(group,set())}
        younger={x for x,v in rep.items() if group in prior.get(v,set())}
        unknown={x for a,b,p in relations if p=="unordered" and (a in same or b in same)
                        for x in (a,b) if x not in same}
        put=[p for p in doc["placements"] if p["event"]==k and (not tree or p["tree"]==tree)]
        report[k]=dict(title=e["title"]["zh"],knowledge=e["knowledge"],
            taxa=e["taxa"],organisms=e.get("organisms",[]),
            **({field:e[field] for field in ("lineage","location","source","reportedAs")} if "lineage" in e else {}),
            older=sorted(older),younger=sorted(younger),simultaneous=sorted(same-{k}),
            explicitly_unordered=sorted(unknown),placements=put,estimates=e.get("times",[]),
            time_claims=[r for r in doc.get("temporal",[]) if r["subject"]==k],
            bounds_by_method={name:fit[group] for name,fit in tests.items()},evidence=e["evidence"])
    involved=set(report)
    return dict(release=doc["release"],unit="Ma",path=path,events=report,
        inconsistent_methods=sorted(m for m,t in tests.items() if any(not r["consistent"] for r in t.values())),
        relations=[r for r in doc["relations"] if r["predicate"] in ("precedes","simultaneous","unordered")
                   and (r["from"] in involved or r["to"] in involved)],
        interpretation="按 ID 显示。先后约束在整份文档上计算，未比较的事件不自动排序。统计区间与模型条件分列。")
