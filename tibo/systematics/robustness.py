"""How much resolution survives explicit choices of support and direct identifiers?"""
from collections import Counter,defaultdict
from . import ensure,dump,tsv
from .genetic import project


def screens(c,study="core"):
    g,t=getattr(c,study),c.trees["kew4"]
    conflicts=defaultdict(set)
    probes=[("any_identifier",g.probes),("runs",c.genetic.probes)]
    singleton={(r["study"],r["sample"]) for r in g.pairs if r["same_set"] and "," not in r["identifiers"]}
    for mode in ("same_set","single_identifier"):
        out={}
        for study,exact in g.complete.items():
            pairs={k:v for k,v in exact.items() if mode=="same_set" or (study,k) in singleton}
            out[study]=project(t,c.trees[study],pairs)
        probes.append((mode,out))
    for mode,studies in probes:
        for peer,table in studies.items():
            conflicts[mode].update(k for k,r in table.items() if r[0]=="conflict")
    ensure(all(m<=conflicts["any_identifier"] for m in conflicts.values()),"subset added an incompatible split")
    paths=defaultdict(list)
    for r in g.projections:
        if r["state"]=="shared":
            paths[r["node"]].append(r)
    assessments=[]
    for k in t.pre:
        if k==t.root or not t.children[k]:
            continue
        raw=t.records[k]
        item=paths[k]
        equivalent=sorted(s for s,m in g.exact.items() if k in m)
        unique=sorted(r["peer"] for r in item if r["source_path"]==r["peer_path"]==1)
        level="unique_projection" if unique else ("collapsed_chain" if item else "unassessed")
        if k in conflicts["any_identifier"]:
            level="crossing"
        included=k in g.keep
        assessments.append(dict(node=k,id=g.identifiers[k],retained=int(included),scope=level,
            shared_projection=",".join(sorted(r["peer"] for r in item)),single_edge=",".join(unique),
            same_descendant_sets=",".join(equivalent),
            **{field:raw[field] for field in ("q1","pp1","wastral")},
            **{mode:int(k in conflicts[mode]) for mode,_ in probes}))
    scenarios=[]
    supported=set()
    for qmin in (1/3,0.4,0.5,2/3):
        gate={r["node"] for r in assessments if r["q1"] and float(r["q1"])>qmin}
        for score in ("q1_only","pp1","wastral","both"):
            fields=() if score=="q1_only" else (("pp1","wastral") if score=="both" else (score,))
            strong={k for k in gate if all(t.records[k][f] and float(t.records[k][f])>=0.95 for f in fields)}
            unavailable=sum(any(not t.records[k][f] for f in fields) for k in gate)
            for mode,_ in probes:
                keep=strong-conflicts[mode]
                n=len(keep)
                scenarios.append(dict(q1_above=qmin,require_095=score,comparison=mode,eligible=len(gate),
                    missing_measure=unavailable,before_projection=len(strong),crossing=len(strong)-n,
                    nonroot_internal=n,added_vs_core=len(keep-g.keep),
                    removed_vs_core=len(g.keep-keep)-len(t.tips)-1))
                if qmin==0.5 and score=="q1_only" and mode=="any_identifier":
                    ensure(keep==g.keep-set(t.leaf.values())-{t.root},"default screen not reproducible")
                if qmin==2/3 and score=="both" and mode=="any_identifier":
                    supported=keep
    selected={r["node"] for r in assessments if r["node"] in supported and r["single_edge"]}
    ensure(selected<=g.keep,"conservative subset includes foreign branches")
    for r in assessments:
        r["conservative_subset"]=int(r["node"] in selected)
    report=dict(retained_scope=dict(Counter(r["scope"] for r in assessments if r["retained"])),
        same_descendant_sets=sum(bool(r["same_descendant_sets"]) for r in assessments if r["retained"]),
        strong=len(supported),strong_unique=len(selected),
        condition="q1 > 2/3, pp1 and wastral each recorded and >= 0.95, no identifier crossing, "
                  "at least one matching non-trivial one-edge projection on both sides")
    return scenarios,assessments,report


def products(c,study="core"):
    scenarios,assessments,report=screens(c,study)
    yield "sensitivity.tsv",tsv(scenarios)
    yield "scope.tsv",tsv(assessments)
    yield "sensitivity.json",dump(report)
    keys={r["id"] for r in assessments if r["conservative_subset"]}
    yield "conservative-subset.nwk",c.edition(study)[1].newick(keep=keys)
