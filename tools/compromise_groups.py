"""Re-evaluate universal material groups allowing arbitrary positive study weights."""
import argparse
from collections import defaultdict,Counter
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from compromise_scores import stored
from extend_roster import (files,register,Universe,DATA,Index,rows,check_file,stores,ensure,dump,
                           anchor_map,limits,unpack)
from tibo.systematics.compromise import skyline,winners,dot
from tibo.systematics.compatibility import maximal,MODES
from tibo.systematics.insertion import packed
from tibo.systematics.panels import PANELS
from tibo.validate import read

METHODS=("indicator","positive","pareto")
TRIALS=("full_indicator","full_positive","full_pareto","positive","pareto","positive_guarded","pareto_guarded",
        "positive_wide","pareto_wide")


def vectors(studies,panel,weights,projection,n):
    cols=[weights[k] for k in panel]
    indices=[projection[label] for label in studies]
    for i in range(n):
        yield tuple(col[ix[i]] for col,ix in zip(cols,indices,strict=True))


def encode(values):
    return ",".join(map(str,values))


def resolve(q,include,panels,choices,scores,mapped,n):
    domains=[choices[k] for k in panels]
    indicator=frozenset().union(*maximal(domains).values())
    shared=set.intersection(*domains)
    if shared:
        ensure(indicator==shared,"joint optimum not reproduced")
        front=[(0,)*len(panels)]
        exact=winners(front)
        at={front[0]:shared}
    else:
        values=list(vectors(include,panels,scores,mapped,n))
        front=skyline(values)
        exact=winners(front)
        at={k:set() for k in front}
        for i,x in enumerate(values,1):
            if x in at:
                at[x].add(i)
    positive=set()
    pareto=set()
    lines=[]
    for v in front:
        w,vertices=exact[v]
        pareto.update(at[v])
        if w:
            ensure(len(w)==len(panels) and min(w)>0 and dot(v,w)==max(dot(p,w) for p in front),
                   "invalid weight witness")
            positive.update(at[v])
        lines.append(dict(unit=q,panels=encode(panels),scores=encode(v),edges=len(at[v]),locations=packed(at[v]),
                   indicator=packed(indicator.intersection(at[v])),weights=encode(w),
                   vertices=";".join(map(encode,vertices))))
    ensure(positive and positive<=pareto and (not shared or positive==pareto==shared),"incomplete frontier")
    rec=dict(unit=q,panels=encode(panels),common=len(shared),points=len(front),supported=sum(bool(v[0]) for v in exact.values()),
             indicator=packed(indicator),positive=packed(positive),pareto=packed(pareto))
    return rec,lines,(indicator,positive,pareto)


def options(tree,label,ext,compatible,pos,archive,queries,out):
    n=len(tree.pre)
    report=read(archive/"manifest.json")
    scores={}
    mapped={}
    all_cases=defaultdict(lambda:defaultdict(list))
    choices=defaultdict(dict)
    for r in report["panels"]:
        key,study=r["panel"],r["study"]
        ensure(PANELS[key][1]==study and key not in scores and check_file(archive/(key+".tsv.gz"))==r["scores"] and
            check_file(pos/(key+".tsv"))==r["placements"] and
            check_file(pos/(study+"-positions.tsv.gz"))==r["mapping"] and
            check_file(DATA/PANELS[key][0]/"topologies.tsv.gz")==r["genes"],"incorrect score inputs")
        if study not in mapped:
            mapped[study]=[int(item["edge"])-1 for item in rows(pos/(study+"-positions.tsv.gz"))]
        projection=mapped[study]
        ensure(len(projection)==n and set(projection)==set(range(r["width"])),"incomplete projection")
        offset=defaultdict(set)
        for i,j in enumerate(projection,1):
            offset[j+1].add(i)
        table=stored(archive,key)
        scores[key]=table
        multiple=set()
        for case in rows(pos/(key+".tsv")):
            q=case["unit"]
            ensure(key not in choices[q],"duplicate study record")
            all_cases[q][study].append(key)
            winners=unpack(case["optima"])
            choices[q][key]=set.union(*(offset[x] for x in winners))
            if q in table:
                multiple.add(q)
                v=table[q]
                ensure(len(v)==r["width"] and max(v)==0 and v[0]==-int(case["best"]) and
                       {i for i,x in enumerate(v,1) if not x}==winners,"score and optimum disagree")
        ensure(multiple==table.keys(),"undeclared score record")
    ensure(scores.keys()==PANELS.keys() and choices.keys()==set(queries),"incomplete score panel")
    results=[]
    frontiers=[]
    conditions=[]
    intervals=defaultdict(list)
    for q,r,p in zip(queries,rows(ext/(label+"-choices.tsv.gz")),
                     rows(compatible/(label+"-profiles.tsv.gz")),strict=True):
        ensure(q==p["unit"]==r["unit"],"different registration order")
        studies=sorted(all_cases[q])
        primary=unpack(p["compatible"])
        guarded=set.union(*(unpack(p[k]) for k in MODES))
        old=unpack(r["hull"])
        full=[set(),set(),set()]
        withdrawals=[set(),set(),set()]
        if len(studies)==1:
            for item in full+withdrawals:
                item.update(set.union(*choices[q].values()))
        else:
            weights={k:scores[k][q] for k in choices[q]}
            for omit in [None,*studies]:
                selected=[s for s in studies if s!=omit]
                for panels in product(*(sorted(all_cases[q][s]) for s in selected)):
                    record,front,sets=resolve(q,selected,panels,choices[q],weights,mapped,n)
                    frontiers.extend(front)
                    conditions.append(dict(**record,omitted=omit or ""))
                    for i,locations in enumerate(sets):
                        withdrawals[i].update(locations)
                        if omit is None:
                            full[i].update(locations)
        a,b,c=full
        x,y,z=withdrawals
        ensure(a<=primary<=guarded<=old and a<=x<=guarded and b<=y<=z and c<=z,"inconsistent score sets")
        trial=dict(full_indicator=a,full_positive=b,full_pareto=c,positive=primary|b,pareto=primary|c,
                   positive_guarded=guarded|y,pareto_guarded=guarded|z,positive_wide=old|y,pareto_wide=old|z)
        result=dict(unit=q,studies=encode(studies),primary=len(primary),guarded=len(guarded),wide=len(old),
          promoted=len(b-a),discarded=len(a-b),unsupported=len(c-b),new_primary=len(b-primary),
          add_positive=len(y-old),add_pareto=len(z-old),positive_outside=packed(y-old),pareto_outside=packed(z-old))
        for k in TRIALS:
            intervals[k].append(trial[k])
            result[k]=packed(trial[k])
        results.append(result)
    stores(out/(label+"-frontier.tsv.gz"),frontiers)
    stores(out/(label+"-profiles.tsv.gz"),conditions)
    stores(out/(label+"-options.tsv.gz"),results)
    def count(key):
        return sum(bool(r[key]) for r in results)
    summary=dict(label=label,profiles=len(conditions),conflicts=sum(r["common"]==0 for r in conditions),
            nonsupported=sum(r["points"]-r["supported"] for r in conditions),
            maximum=max(r["points"] for r in conditions),vectors=len(frontiers),
            positions={k:sum(len(s) for s in intervals[k]) for k in TRIALS},
            units={k:count(k) for k in ("promoted","discarded","unsupported","new_primary","add_positive","add_pareto")})
    print(summary,flush=True)
    return intervals,summary


def analyze(series,base,pos,ext,compatible,scores,dest,extent=None):
    world=Universe(register(extent)[0],extent)
    basis=None
    trials=defaultdict(list)
    reports=[]
    for label,file,source in files(base,pos,series):
        t=Index(rows(file))
        ensure(check_file(file)==read(scores/label/"manifest.json")["anchor"],"candidate tree changed")
        keys=anchor_map(t,world.labels)
        if basis is None:
            basis={keys[r["anchor"]]:(r["anchor"],r["anchor_id"]) for r in rows(ext/"anchors.tsv.gz")}
        sets,summary=options(t,label,ext,compatible,source,scores/label,world.queries,dest)
        reports.append(summary)
        for k in TRIALS:
            proof={keys[v]:p for v,p in limits(t,sets[k]) if keys[v] in basis}
            ensure(proof.keys()==basis.keys(),"screened projection changed")
            trials[k].append(proof)
    old=Index(rows(ext/"hierarchy.tsv.gz"))
    membership={"strict":{k for k in old.pre if old.children[k]}}
    comp=Index(rows(compatible/"hierarchy.tsv.gz"))
    membership["compatible"]={k for k in comp.pre if comp.children[k]}
    output={}
    for label in TRIALS:
        cases=list(world.decisions(basis,trials[label]))
        groups={r["id"] for r,g in cases if r["decision"]!="peer_crossing"}
        membership[label]=groups
        table=list(world.hierarchy(cases))
        tree=Index(table)
        ensure(tree.leaf.keys()==old.leaf.keys() and tree.root==old.root and
               all(r["id"] not in groups or set(tree.descendants(r["id"]))==g for r,g in cases),
               "changed membership")
        stores(dest/(label+"-decisions.tsv.gz"),(r for r,g in cases))
        stores(dest/(label+"-hierarchy.tsv.gz"),table)
        output[label]=dict(retained=len(groups)-1,vetoes=len(cases)-len(groups),root_fan=len(tree.children[tree.root]),
                   strict_lost=len(membership["strict"]-groups),compatible_lost=len(membership["compatible"]-groups),
                   beyond_strict=len(groups-membership["strict"]))
        print(label,output[label],flush=True)
    for a,b in [("positive","compatible"),("pareto","positive"),("full_pareto","full_positive"),
                ("positive_wide","strict"),("pareto_wide","positive_wide"),("pareto_guarded","positive_guarded")]:
        ensure(membership[a]<=membership[b],"order of retained groups reversed")
    for start in ("positive","pareto"):
        ensure(membership[start+"_wide"]<=membership[start+"_guarded"]<=membership[start]<=membership["full_"+start],
               "inconsistent nesting")
    stores(dest/"comparison.tsv.gz",(dict(id=k,**{m:int(k in s) for m,s in membership.items()})
        for k in sorted(set.union(*membership.values()))))
    (dest/"summary.json").write_text(dump(dict(basis=series,method="linear-compromise-1",fits=reports,
                                     outcomes=output,labels_used=False)))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    for k in ("archive","positions","extensions","compatible","scores","output","verify"):
        p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    with TemporaryDirectory() as d:
        dest=a.output or Path(d)/"fits"
        dest.mkdir(parents=True)
        source=a.verify or DATA/"compromise"/name
        analyze(a.series,a.archive or DATA/("inference" if a.series==10 else "regraft"),
                  a.positions or DATA/"positions"/name,a.extensions or DATA/"extensions"/name,
                  a.compatible or DATA/"compatible"/name,a.scores or source/"scores",dest)
        if not a.output:
            hashes=lambda folder:{p.name:check_file(p) for p in folder.iterdir() if p.is_file()}
            ensure(hashes(dest)==hashes(source/"fits"),"changed consensus")
            print("verified")
