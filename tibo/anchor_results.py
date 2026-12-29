"""G50. How the provisional membership tests act on already registered anchors.

All denominators are reported. The frozen position is an internal comparator.
No subgroup constitutes an external set of proven correct answers.
"""
import argparse
import gzip
import json
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path

from .anchor_scores import SCORES
from .anchor_trials import AnchorDesign,HOME,VERSION,COUNTS
from .benchmark import deliver
from .boundary_input import LAYERS,SOURCES
from .boundary_results import RESULTS as G40
from .early_decisions import source
from .marker_results import TARGETS
from .placement_input import STRATEGY
from .systematics import dump,ensure,rows,tsv

RESULTS=HOME/"results"
MAPPING={"L":"IB","R":"IC","C":"OB","D":"O*"}
VIEWS_USED={"split":("o","i",True),"whole":("o","i",False),"paired_split":("co","ci",True),"paired_whole":("co","ci",False)}
OUTCOMES=("same","opposite","conflict","silent")
COUNTS_USED=("trials","none","outer","inner","both","test_outer","test_inner","test_both",
             "either_test",*OUTCOMES,"side_same","side_other","d_b","d_c","original_measurable","original_testable")


def require_independent(home=HOME,counts=COUNTS,scores=SCORES):
    out={}
    for folder,name in ((counts,"ledger.tsv.gz"),(scores,"grades.tsv.gz")):
        raw=gzip.decompress(source(folder,name).read_bytes())
        ref=home/"independent"/name
        expected=gzip.decompress(ref.read_bytes()) if ref.exists() else ref.with_suffix("").read_bytes()
        ensure(raw==expected,"independent mismatch "+name)
        out[name]=sha256(raw).hexdigest()
    return out


def signal(row,kind,split):
    v=row[kind+"_vote"]
    if v not in ("B","C"): return ""
    if split and not (v==row[kind+"_half0"]==row[kind+"_half1"]): return ""
    return v


def eligible(row,kind,split):
    return (int(row[kind+"_n0"])>=2 and int(row[kind+"_n1"])>=2) if split else int(row[kind+"_n"])>=2


def grade(arm,o,i):
    ensure(arm in MAPPING and o in ("","B","C") and i in ("","B","C"),"unknown arm or vote")
    inside=arm in ("L","R")
    positive=i if inside else o
    negative=o if inside else i
    status="conflict" if positive and negative else "same" if positive else "opposite" if negative else "silent"
    local=""
    if positive:
        local=("d_"+positive.lower() if arm=="D" else "side_same" if MAPPING[arm][1]==positive else "side_other")
    return status,local


def readout(row,view):
    a,b,split=VIEWS_USED[view]
    o=signal(row,a,split)
    i=signal(row,b,split)
    exterior,interior=int(row[a+"_n"])>0,int(row[b+"_n"])>0
    oc,ic=eligible(row,a,split),eligible(row,b,split)
    ensure((not o or oc) and (not i or ic),"impossible direction")
    arm=row["arm"]
    status,local=grade(arm,o,i)
    cover="both" if exterior and interior else "outer" if exterior else "inner" if interior else "none"
    flags=["trials",cover,status]
    if local: flags.append(local)
    if oc: flags.append("test_outer")
    if ic: flags.append("test_inner")
    if oc and ic: flags.append("test_both")
    if oc or ic: flags.append("either_test")
    if interior if arm in ("L","R") else exterior: flags.append("original_measurable")
    if ic if arm in ("L","R") else oc: flags.append("original_testable")
    return flags,o,i


def membership(design):
    scopes={"all":set(design.candidates)}
    for l in LAYERS:
        scopes[l]={n for n,c in design.claims[l].items() if c.kept and c.ways>1}
        scopes[l+"_new"]={r["node"] for r in rows(source(G40,"new.tsv.gz")) if r["layer"]==l and r["policy"]==STRATEGY[l]}
        ensure(scopes[l+"_new"]<=scopes[l]<=scopes["all"],"mismatched original target")
    ensure(TARGETS<=scopes["all"],"missing predeclared comparisons")
    return scopes


def expand(counts):
    ensure(counts["trials"]==sum(counts[x] for x in OUTCOMES)==sum(counts[x] for x in ("outer","inner","both","none")),"lost trial")
    return {k:counts[k] for k in COUNTS_USED}


def compute():
    hashes=require_independent()
    d=AnchorDesign()
    scopes=membership(d)
    membership_by_node={n:[s for s,items in scopes.items() if n in items] for n in d.candidates}
    marks=defaultdict(Counter)
    strata=defaultdict(Counter)
    by_unit=defaultdict(Counter)
    exceptions=[]
    registered=Counter()
    seen=set()
    for r in rows(source(SCORES,"profiles.tsv.gz")):
        n,p,u,arm,src=(r[f] for f in ("node","panel","unit","arm","source"))
        ensure((n,p,u) not in seen and d.roles[n,p][u]==arm and d.anchor[u]==r["anchor"] and
               d.groups[n,p][u]==(r["record"],int(r["tip"])),"unexpected trial identity")
        seen.add((n,p,u))
        registered[p]+=1
        ensure(int(r["co_n"])==int(r["ci_n"])<=min(int(r["o_n"]),int(r["i_n"])) and
               max(int(r["o_n"]),int(r["i_n"]))<=int(r["present"])<=int(r["loci"]),"incoherent coverage")
        for view in VIEWS_USED:
            flags,o,i=readout(r,view)
            marks[n,p,view].update(flags)
            for selection in membership_by_node[n]:
                strata[selection,view,p,arm,src].update(flags)
            if "opposite" in flags or "conflict" in flags or "side_other" in flags:
                exceptions.append(dict(node=n,panel=p,view=view,unit=u,record=r["record"],anchor=r["anchor"],
                   tip=r["tip"],source=src,arm=arm,expected=MAPPING[arm],O=o,I=i,status=flags[2],
                   local=flags[3] if flags[3] in ("side_other","side_same","d_b","d_c") else "",sets=",".join(membership_by_node[n])))
            if view=="split": by_unit[p,u,src].update(flags)
    ensure(registered=={p:v["pairs"] for p,v in d.panel_stats.items()},"incomplete trial population")
    out=defaultdict(list)
    for (scope,view,p,arm,src),v in sorted(strata.items()):
        out["strata"].append(dict(scope=scope,view=view,panel=p,arm=arm,source=src,**expand(v)))
    for (p,u,src),v in sorted(by_unit.items()):
        out["units"].append(dict(panel=p,unit=u,source=src,**expand(v)))
    for n,where in sorted(membership_by_node.items()):
        for p in SOURCES:
            arms=Counter(d.roles[n,p].values())
            for view in VIEWS_USED:
                v=marks[n,p,view]
                ensure(v["trials"]==sum(arms.values()),"uncovered node")
                rec=dict(node=n,panel=p,view=view,sets=",".join(where),
                         **{a:arms[a] for a in "LRCD"},**expand(v))
                out["nodes"].append(rec)
                if n in TARGETS: out["targets.tsv"].append(rec)
    for scope,ns in scopes.items():
        for view in VIEWS_USED:
            for panel in (*SOURCES,"all"):
                values=Counter()
                nodes=Counter()
                for n in ns:
                    v=Counter()
                    for p in SOURCES if panel=="all" else (panel,): v.update(marks[n,p,view])
                    values.update(v)
                    nodes.update(v.keys())
                out["summary.tsv"].append(dict(scope=scope,view=view,panel=panel,targets=len(ns),
                          **expand(values),**{"nodes_"+k:nodes[k] for k in COUNTS_USED}))
    if exceptions: out["exceptions"]=exceptions
    meta=dict(version=VERSION,verified=hashes,profiles=len(seen),rows={k:len(v) for k,v in out.items()})
    return {(k if k.endswith(".tsv") else k+".tsv.gz"):tsv(v) for k,v in out.items()}|{"summary.json":dump(meta)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path)
    path=parser.parse_args().out
    print(deliver(path or RESULTS,compute(),path is None))
