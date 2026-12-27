"""Repeat the archived marine sensitivity analysis after replacing the registration only."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from constrained_marine import design, prior, updated, evaluate, OLD, CASES, TRIALS, Combined
from tibo.systematics import DATA, rows, ensure, tsv, dump
from tibo.systematics.focus_profile import FOCUS, restrict, Index
from tibo.systematics.insertion import register
from tibo.systematics.registrations import DIR, normalized
from tibo.systematics.registry import Registered, registered_inputs
from tibo.systematics.synthesis import MODES, identifiers, profile, source_trees
from tibo.validate import read
from audit_catalogue import compare

BASE=DIR/"expanded"


def selection(out):
    old,roster,records=design()
    focus=Index(rows(BASE/"extent/hierarchy.tsv.gz"))
    selected=frozenset(focus.descendants(FOCUS))
    _,items=register(BASE/"extent")
    new={m:r for m,r in items.items() if r["unit"] in selected}
    ensure(new.keys()==roster.keys() and len(selected)==362,"record set changed")
    transition=[]
    for k,v in sorted(roster.items()):
        n=new[k]
        ensure(all(n[x]==v[x] for x in ("genealogy","sample","record")),"identity changed")
        transition.append(dict(record=k,source=v["genealogy"],sample=v["sample"],old=v["unit"],current=n["unit"]))
    (out/"membership.tsv").write_text(tsv(transition))
    return selected,new,records


def original(selected):
    registration=Registered(*normalized(registered_inputs(),"expanded"))
    trees=source_trees()
    raw=trees["kew4"]
    start=Index(raw.contraction(raw.screen()))
    ids=identifiers()
    for name in OLD:
        rule,mode=name.split("_",1)
        exact,screen=MODES[mode]
        p,units,_,_=profile(registration,trees,ids,exact,screen,start=None if rule=="prior" else start)
        ensure(exact and selected<={r["unit"] for r in units},"unexpected partition")
        small={"gen."+s:restrict(t,selected) for s,t in p.trees.items()}
        yield name,(small,None,"archived")


def summarize(out):
    counts=[]
    changes=[]
    inputs={"binary":("field","scope","root","gain","loss"),
            "ratios":("field","scope","root"),"four":("scope","costs","start")}
    for case in TRIALS:
        old=DATA/"marine/g10"/case
        new=out/case
        before=read(old/"summary.json")
        after=read(new/"summary.json")
        row=dict(trial=case,old_units=before["units"],units=after["units"],scope=after["scope"],
                 old=before["primary"],current=after["primary"],conflicts=after["conflicts"])
        for name,fields in inputs.items():
            def answers(folder):
                groups=defaultdict(set)
                for r in rows(folder/(name+".tsv")):
                    key=tuple(r[x] for x in fields)
                    # Keep entire attainable signatures. Ignore a numbering change or an absent example.
                    val=tuple((k,v) for k,v in r.items() if k not in (*fields,"coded","positive","units",
                               "profiles","spectrum","on_witness"))
                    groups[key].add(val)
                return groups
            a,b=answers(old),answers(new)
            changed=0
            for key in sorted(a.keys()|b.keys()):
                if a[key]!=b[key]:
                    changes.append(dict(trial=case,table=name,condition=",".join(key),
                        previous=dump(sorted(a[key])).replace("\n",""),current=dump(sorted(b[key])).replace("\n","")))
                    changed+=1
            row[name]=len(a.keys()|b.keys())
            row[name+"_different"]=changed
        # A complete row comparison additionally preserves which optimal
        # combinations occur together on each refinement and any tied roots.
        for table in (["binary","ratios","four"] + ([] if case=="chen" else ["triples"])):
            def values(folder):
                return [{k:v for k,v in r.items() if k not in ("units","coded","positive","on_witness")}
                        for r in rows(folder/(table+".tsv"))]
            row[table+"_exact"]=int(values(old)==values(new))
        counts.append(row)
    (out/"comparison.tsv").write_text(tsv(counts))
    (out/"changed.tsv").write_text(tsv(changes) or "trial\ttable\tcondition\tprevious\tcurrent\n")


def build(out):
    out.mkdir()
    plan=selection(out)
    for case,inputs in original(plan[0]):
        evaluate(case,plan,inputs,out/case)
    c=Combined(BASE/"base/scores/candidate.tsv.gz",BASE/"positions",BASE/"mobile",
               with_loci=False,extent=BASE/"extent")
    for case in CASES:
        evaluate(case,plan,updated(c,BASE,case,plan[0]),out/case)
    evaluate("chen",plan,prior("chen",plan[1]),out/"chen")
    summarize(out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DIR/"marine")
    a=p.parse_args()
    with TemporaryDirectory() as tmp:
        out=a.output or Path(tmp)/"control"
        build(out)
        if not a.output:
            compare(a.verify,out)
