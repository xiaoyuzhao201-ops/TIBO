"""Export the published-tree objections to the 94 locus-supported G22 candidates.

Use the child of the observed MRCA as a witness. The procedure is independent
of the precomputed index of crossing sets. Do not change a classification.
"""
from collections import Counter
from pathlib import Path
import argparse
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo import ROOT
from tibo.systematics import rows,ensure,tsv
from tibo.systematics.corroboration import FOLDER
from tibo.systematics.inferred import numeric
from tibo.systematics.genetic import project
from tibo.systematics.registrations import DIR,normalized,registered_inputs,match
from tibo.systematics.materials import STUDIES


def assess(group,t,peers):
    mapping={v:k for k,v in peers.items()}
    ensure(len(mapping)==len(peers),"multiple samples assigned to one peer")
    selected={peers[s] for s in group if s in peers}
    result=dict(status="unassessed",usable=len(selected),branch="",inside="",outside="",other="",
                sample_x="",sample_y="",sample_z="")
    if len(selected)<2 or len(selected)==len(peers):
        return result
    root=t.mrca(selected)
    actual=set(t.descendants(root))&mapping.keys()
    if actual==selected:
        return dict(result,status="shared",branch=root)
    for child in t.children[root]:
        here=set(t.descendants(child))&actual
        if selected&here and here-selected:
            x,y,z=min(selected&here),min(here-selected),min(selected-here)
            ensure(mapping[x] in group and mapping[z] in group and mapping[y] not in group,
                   "incorrect opposing placement")
            return dict(result,status="conflict",branch=child,inside=x,outside=y,other=z,
                        sample_x=mapping[x],sample_y=mapping[y],sample_z=mapping[z])
    return dict(result,status="compatible")


def generate():
    t,keys,_,_,_=normalized(registered_inputs(numeric()),"expanded")
    units=list(rows(DIR/"expanded/extent/units.tsv.gz"))
    cases=[r for r in rows(FOLDER/"results/decisions.tsv.gz") if r["genetic"]=="1" and r["published"]=="0"]
    ensure(len(cases)==94,"different case roster")
    literal={r["kew4"]:r["nuclear"] for r in rows(FOLDER/"runs/pairs.tsv.gz")}
    paired={r["node"]:r for r in rows(FOLDER/"runs/matched/summary.tsv.gz")}
    for s in STUDIES[1:]:
        every=match(keys["kew4"],keys[s])
        strict={r["kew4"]:r[s] for r in units if r["kew4"] and r[s]}
        ensure(strict.items()<=every.items(),"non-subset registration")
        checks={name:project(t["kew4"],t[s],links)
                for name,links in [("overlap",every),("same_unit",strict)]+
                ([("literal_runs",literal)] if s=="nuclear" else [])}
        for row in cases:
            if row["tree_"+s]!="conflict":
                continue
            node=row["node"]
            candidates=set(t["kew4"].descendants(node))
            scopes=[("overlap",every),("same_unit",strict)]
            if s=="nuclear":
                scopes.append(("literal_runs",literal))
            test=paired.get(node,{})
            for name,links in scopes:
                result=assess(candidates,t[s],links)
                ensure(name!="overlap" or result["status"]=="conflict","published crossing changed")
                expected=checks[name].get(node,("unassessed",))[0]
                ensure(result["status"]==expected,"independent projection mismatch")
                both=(test.get("direct")=="1" and test["kew4"]==test["nuclear"]=="ab")
                if both:
                    ensure(min(float(test[k+"_min_without_one"]) for k in ("kew4","nuclear"))>0.5,
                           "incorrect majority")
                fields={k:test.get(k,"") if name=="literal_runs" else "" for k in
                        ("direct","decisive","kew4","nuclear","kew4_min_without_one","nuclear_min_without_one")}
                yield dict(node=node,id=row["id"],confirming=row["confirming"],peer=s,
                           policy=name,available=len(links),**result,
                           literal_both=int(both) if name=="literal_runs" else "",**fields)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    dest=ROOT/"docs/research/145-disagreements.tsv"
    data=list(generate())
    ensure(len({r["node"] for r in data})==94,"missing case")
    observed=Counter((r["policy"],r["status"]) for r in data)
    ensure(observed=={("overlap","conflict"):95, ("same_unit","conflict"):95,
                      ("literal_runs","conflict"):49, ("literal_runs","shared"):38,
                      ("literal_runs","unassessed"):5},"unexpected projection result")
    retained=[r for r in data if r["status"]=="conflict" and r["literal_both"]==1]
    ensure(len(retained)==48 and len({r["branch"] for r in retained})==44,"literal contrast changed")
    if args.write:
        dest.write_text(tsv(data),encoding="utf-8")
    ensure(dest.read_text(encoding="utf-8")==tsv(data),"changed objections")
    print(Counter((r["peer"],r["policy"],r["status"],r["literal_both"]) for r in data))
    for policy in ("overlap","same_unit","literal_runs"):
        cases=[r for r in data if r["policy"]==policy and r["status"]=="conflict"]
        print(policy,len(cases),len({r["node"] for r in cases}),len({(r["peer"],r["branch"]) for r in cases}))
