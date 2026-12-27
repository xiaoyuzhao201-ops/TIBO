"""Separate topology screens and direct, gene-based repeat observations.

The projected edge's original sister must survive. Otherwise a newly
adjacent arm could have an unrelated history. A missing arm does not
provide supporting evidence, a majority, or evidence of absence.
"""
from collections import Counter
from pathlib import Path
from . import DATA, rows, ensure, check_file, tsv, dump
from .inferred import Inferred,numeric
from .registrations import DIR, normalized, registered_inputs
from .extent import _write
from .tree import Index
from .panels import PANELS

VERSION="g20261226.22"
FOLDER=DATA/"agreements/g10"
TESTS={"nuclear":("z24","z24retained","z24cut","z24raw"),
       "chen":("chen","chen50"),"onekp":("onekp","onekpraw")}
REDUCTIONS=("paired_kew4","paired_nuclear")
VIEWS=("local","published","no_contrary","genetic","both")
LABELS={"local":"通过 Kew 局部和全量删一条件","published":"通过扩展登记下的发表树筛选",
        "no_contrary":"没有直接的稳健反向位点证据","genetic":"至少一套研究在所有处理均稳健同向",
        "both":"发表树无交叉且有稳健位点复核"}
SOURCES=tuple(k for group in TESTS.values() for k in group)+REDUCTIONS


def direction(r,key):
    if r is None:
        return "absent"
    if not int(r["direct"]):
        return "changed_sister"
    if not int(r["decisive"]):
        return "unseen"
    vote=r[key]
    ensure(vote in ("ab","ac","bc","") and (not vote or int(r["decisive"])>=2),
           "invalid direct majority")
    return vote or "undecided"


def evidence(peers,matched):
    sub={}
    for p in PANELS:
        sub[p]={}
        for r in rows(peers/p/"evidence.tsv.gz"):
            node=r["node"]
            ensure(node not in sub[p],"repeated projected edge")
            sub[p][node]=direction(r,"robust")
    for p in REDUCTIONS:
        sub[p]={}
    for r in rows(matched/"summary.tsv.gz"):
        for p in REDUCTIONS:
            ensure(r["node"] not in sub[p],"repeated paired edge")
            sub[p][r["node"]]=direction(r,p.removeprefix("paired_"))
    for group in [(*TESTS["nuclear"],*REDUCTIONS),TESTS["chen"],TESTS["onekp"]]:
        head=sub[group[0]]
        for name in group[1:]:
            ensure(head.keys()==sub[name].keys() and all((v=="changed_sister")==
                (sub[name][k]=="changed_sister") for k,v in head.items()),"different projected branches")
    return sub


def criterion(row,scores):
    local=row["local_gate"]=="candidate"
    published=bool(row["retained"])
    ensure(not published or local,"noncandidate was retained")
    positive=[]
    for ref,panels in TESTS.items():
        conditions=panels+REDUCTIONS if ref=="nuclear" else panels
        if all(scores[p]=="ab" for p in conditions):
            positive.append(ref)
    opposing=[p for p in SOURCES if scores[p] in ("ac","bc")]
    tested=[p for p in SOURCES if scores[p] in ("ab","ac","bc","undecided")]
    direct=[p for p in SOURCES if scores[p] not in ("absent","changed_sister")]
    safe=local and not opposing
    corroborated=safe and bool(positive)
    return dict(local=int(local),published=int(published),no_contrary=int(safe),
                genetic=int(corroborated),both=int(published and corroborated),
                confirming=",".join(positive),opposing=",".join(opposing),
                tested=len(tested),direct=len(direct))


def evaluate(g,table):
    assignments={r["node"]:r for r in g.decisions if r["local_gate"]}
    for s,d in table.items():
        ensure(d.keys()<=assignments.keys(),"projected edge is not a candidate branch")
    for k,r in assignments.items():
        scores={s:table[s].get(k,"absent") for s in SOURCES}
        verdict=criterion(r,scores)
        yield dict(node=k,id=r["id"],samples=r["sample_count"],gate=r["local_gate"],
                   screen=r["decision"],q1=r["q1"],original_genes=r["decisive"],
                   **{"tree_"+s:r[s] for s in TESTS},**scores,**verdict)


def result_table(g,decisions,key):
    selected={r["node"] for r in decisions if int(r[key])}
    keep=selected|{g.raw.root}|set(g.raw.leaf.values())
    for r in g.raw.contraction(keep):
        yield dict(id=g.identifiers[r["id"]],parent=g.identifiers.get(r["parent"],""),
                   sample=g.sample_ids.get(r["sample"],""),source=r["id"])


def summarize(decisions,trees):
    data={}
    for view,t in trees.items():
        found=[r for r in decisions if int(r[view])]
        ensure({r["id"] for r in found}=={k for k in t.pre if k!=t.root and t.children[k]},
               "screened tree does not match table")
        data[view]=dict(groups=len(found),excluded_by_published=sum(not int(r["published"]) for r in found),
                        corroborated=sum(bool(r["confirming"]) for r in found),
                        opposing=sum(bool(r["opposing"]) for r in found),no_tests=sum(int(r["tested"])==0 for r in found),
                        root_fan=len(t.children[t.root]),maximum=max(map(len,t.children.values())),
                        polytomies=sum(len(c)>2 for c in t.children.values()),
                        sources=dict(sorted(Counter(r["confirming"] or "none" for r in found).items())))
    return dict(version=VERSION,views=data,panels={s:dict(sorted(Counter(r[s] for r in decisions).items()))
                                             for s in SOURCES})


def build(folder=FOLDER,registrations=DIR,output=None,model=None):
    if model is None:
        model=Inferred(*normalized(registered_inputs(numeric()),"expanded",registrations))
    evidence_table=evidence(folder/"peers",folder/"matched")
    decisions=list(evaluate(model,evidence_table))
    views={k:Index(result_table(model,decisions,k)) for k in VIEWS}
    ensure(list(views["published"].records.values())==list(model.table()),"different published screen")
    info=summarize(decisions,views)
    out=output or folder/"results"
    out.mkdir(parents=True)
    _write(out/"decisions.tsv.gz",tsv(decisions))
    for key,t in views.items():
        _write(out/(key+".tsv.gz"),tsv(t.records[k] for k in t.pre))
    (out/"summary.json").write_text(dump(info))
    return info
