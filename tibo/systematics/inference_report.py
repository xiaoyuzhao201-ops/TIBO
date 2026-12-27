"""Join fitted neighbourhoods, fixed-space deletion diagnostics and screened decisions."""
from collections import Counter
from . import rows,ensure,tsv,dump
from .inferred import SCORES,DIR,STARTS,numeric
from .loci import sides


def records(directory):
    t=numeric()
    decisions={r["node"]:r for r in rows(directory/"branches.tsv")}
    prior={r["id"]:r for r in rows(directory.parent/"locus"/"branches.tsv")}
    keys=(k for k in t.pre if k!=t.root and t.children[k])
    for k,r,d in zip(keys,rows(SCORES/"evidence.tsv.gz"),rows(DIR/"omissions/branches.tsv.gz"),strict=True):
        g=decisions[k]
        ensure(k==r["node"]==d["node"] and g["q1"]==r["q_ab"],"misaligned inferred edge")
        old=prior.get(g["id"],{})
        a,b,c,p=sides(t,k)
        yield dict(node=k,id=g["id"],a=a,b=b,c=c,outside=p,
            total_a=t.n(a),total_b=t.n(b),total_c=t.n(c),total_d=20485-t.n(p),
            g10_decision=g["decision"],g10_retained=g["retained"],peer_crossing=g["conflict"],
            g9_decision=old.get("decision","absent"),published=old.get("node",""),
            **{x:g[x] for x in ("local_gate","starts","matching_sides","passing_starts")},
            **{x:v for x,v in d.items() if x not in ("node","loo")},
            **{x:v for x,v in r.items() if x not in ("node","states")})


def publication(directory):
    data=list(records(directory))
    yield "inference/branches.tsv",tsv(data)
    changes=[r for r in rows(directory/"changes.tsv") if r["keep_g10"]!=r["keep_g9"]]
    changes.sort(key=lambda r:(-int(r["keep_g10"]),-int(r["tips"]),r["id"]))
    yield "inference/membership-changes.tsv",tsv(changes)
    retained=[r for r in data if r["g10_retained"]=="1"]
    added=[r for r in changes if r["keep_g10"]=="1"]
    removed=[r for r in changes if r["keep_g9"]=="1"]
    ensure(len(data)==20473 and len(retained)==11715 and len(added)==204 and len(removed)==445,
           "G10 decision drift")
    yield "inference/summary.json",dump(dict(reference="gen.candidate",fit="fit.g10",ensemble="loci.candidate",
        edges=len(data),decisions=dict(sorted(Counter(r["g10_decision"] for r in data).items())),
        starts=list(STARTS),same_neighbourhoods=sum(r["matching_sides"]=="3" for r in data),
        retained=len(retained),added=len(added),removed=len(removed),
        newly_retained_by_g9_status=dict(sorted(Counter(r["g9"] for r in added).items())),
        no_longer_retained_by_g10_status=dict(sorted(Counter(r["g10"] for r in removed).items())),
        shared=len(retained)-len(added),cells=sum(int(r["genes"]) for r in data),
        decisive=sum(int(r["decisive"]) for r in data),
        retained_decisive=sum(int(r["decisive"]) for r in retained),
        weak_coverage_under20=sum(int(r["decisive"])<20 for r in retained),
        retained_without_complete_ab=sum(int(r["ab"])==0 for r in retained),
        retained_pooled_not_majority=sum(int(r["quartets_ab"])<=int(r["quartets_ac"])+int(r["quartets_bc"]) for r in retained),
        retained_forced_both_halves=sum(r["halves"]=="FF" for r in retained),
        retained_forced_all_tenths=sum(r["tenths"]=="F"*10 for r in retained)))
