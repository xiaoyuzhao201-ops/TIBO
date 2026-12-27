"""Reconstruct four life forms and two-state transitions on recomputed nuclear topologies."""
import argparse
from collections import defaultdict,Counter
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from joint_kernel import convert,constraints,Combined,CASES,topology,manifest
from tibo.systematics import DATA,GEN,rows,tsv,dump,ensure,check_file
from tibo.systematics.common import Profile,implication
from tibo.systematics.tree import Index
from tibo.systematics.focus_profile import FOCUS,FILE,restrict
from tibo.systematics.insertion import register
from tibo.fieldwork import COLUMNS,SCOPES,SOURCES
from tibo.joint import frontiers,classes
from tibo.joint_science import _impose,LEFT,RIGHT,RUPPIA
from tibo.marine import FORMS,kinds,costs,Histories,binary_regimes
from tibo.ancestry import sankoff,origins

OLD=("prior_screen_exact","prior_raw_exact","simultaneous_screen_exact","simultaneous_raw_exact")
TRIALS=(*OLD,*CASES,"chen")


def design():
    anchor=Index(rows(DATA/"extent/hierarchy.tsv.gz"))
    selected=frozenset(anchor.descendants(FOCUS))
    units,items=register()
    roster={k:r for k,r in items.items() if r["unit"] in selected}
    ensure(len(selected)==388 and len(roster)==576,"changed Alismatales set")
    records={}
    for study,name in SOURCES.items():
        data={r["sample"]:r for r in rows(DATA/"habitat"/(name+".tsv"))}
        linked={m:r["sample"] for m,r in roster.items() if r["genealogy"]=="gen."+study}
        ensure(set(linked.values())==data.keys() and len(linked)==len(data),"ecological register mismatch")
        for m,s in linked.items():
            records[m]=data[s]
    return selected,roster,records


def observations(roster,records,field,scope,subset):
    grouped=defaultdict(dict)
    for k,r in records.items():
        unit=roster[k]["unit"]
        if unit not in subset or ("screened" in scope and r["possible_issues"]) or (
           "direct" in scope and r["material_direct"]!="1"):
            continue
        if field=="author_form":
            if r[field] not in FORMS:
                continue
            value=FORMS.index(r[field])
        else:
            if not r[field]:
                continue
            value=int(r[field])
        grouped[unit][k]=value
    obs={}
    detail=[]
    for unit in sorted(grouped):
        values=grouped[unit]
        if len(set(values.values()))==1:
            obs[unit]=next(iter(values.values()))
        else:
            ensure(field=="author_form","conflicting binary assignment")
        detail.append(dict(field=field,scope=scope,unit=unit,state=obs.get(unit,""),
            records=",".join(sorted(values)),values=",".join(str(values[v]) for v in sorted(values))))
    ensure(obs,"empty coding")
    return obs,detail


def prior(name,roster):
    if name=="chen":
        t=Index(rows(GEN/"chen.tsv.gz"))
        match={r["sample"]:r["unit"] for r in roster.values() if r["genealogy"]=="gen.chen"}
        from tibo.systematics.common import mapped
        t=mapped(t,match)
        ensure(len(t.pre)==2*len(t.tips)-1,"nonbinary Chen comparison")
        return {"chen":t},t,"published"
    blocks=defaultdict(list)
    for r in rows(FILE):
        if r["mode"]!=name:
            continue
        if r["sample"]:
            ensure(roster[r["record"]]["unit"]==r["sample"],"incompatible focal ID")
        blocks[r["genealogy"]].append(r)
    ensure(len(blocks)==4,"missing G8 constraint")
    return {k:Index(v) for k,v in blocks.items()},None,"archived"


def updated(c,home,case,focal):
    inputs=home/"fits"/case
    total=len(c.ids)
    t=topology(inputs/"solution.nwk",total+1,total+1)
    sources,_=constraints(c,t,inputs)
    x=convert(t,c.ids)
    small=restrict(x,focal)
    ensure(len(small.pre)==2*len(focal)-1,"unexpected multifurcation in binary witness")
    if x.n(x.mrca(focal))!=len(focal):
        # This restricted tree is known attainable. Do not extrapolate to
        # a larger profile family without a whole-cluster witness.
        return {"witness":small},small,"only_one_witness"
    sub={k:restrict(v,focal) for k,v in sources.items()}
    ensure({k:len(v.tips) for k,v in sub.items()}==dict(kew4=301,z24=178,chen=91,onekp=6),
           "focal overlaps changed")
    a=Index(rows(home/"kernels"/case/"kernel.tsv.gz"))
    return sub,small,"required" if FOCUS in a.records else "replaceable"


def compare_sankoff(t,obs,ordered,start,values):
    data={t.leaf[x]:i for x,i in obs.items()}
    if start is not None:
        data[t.root]=start
    matrix=[list(row) for row in costs(ordered)]
    fit=sankoff(t.children,t.root,data,[0,1,2,3],matrix)
    tests=origins(fit,3)
    ensure(len(values)==1,"binary witness returned several spectra")
    minimum,records=values[0]
    gain=[sum(path[:3]) for _,ps in records for path in ps]
    ensure((minimum,min(gain),max(gain))==(fit["cost"],tests["minimum"],tests["maximum"]),
           "ordinary Sankoff disagrees with transition spectrum")


def check_binary(witness,obs,root,g,l,proposed):
    data={witness.leaf[x]:i for x,i in obs.items()}
    if root is not None:
        data[witness.root]=root
    fit=sankoff(witness.children,witness.root,data,[0,1],[[0,g],[l,0]])
    tests=origins(fit,1)
    ensure(any(score==fit["cost"] and min(a for a,b in pairs)==tests["minimum"] and
           max(a for a,b in pairs)==tests["maximum"] for score,_,pairs in proposed),
           "binary witness not represented in profile")


def packed(pair):
    return "/".join(map(str,pair))


def spectrum(grid):
    return " | ".join(f"{v}="+" ".join(packed(p) for p in pairs) for v,_,pairs in grid)


def add_binary(p,witness,field,scope,obs,results):
    family=frontiers(p,obs)
    f=None if witness is None else frontiers(Profile({"single":witness}),obs)
    info=dict(field=field,scope=scope,units=len(p.leaves),coded=len(obs),positive=sum(obs.values()),profiles=len(family))
    for root in (0,None,1):
        head=dict(**info,root=root if root is not None else "free")
        for g,l in ((1,1),(2,1),(1,2)):
            options=classes(family,root,g,l)
            single=classes(f,root,g,l) if f else []
            if witness is not None:
                ensure(set(single)<=set(options),"witness not a feasible tree")
                check_binary(witness,obs,root,g,l,single)
            for score,states,pairs in options:
                results["binary"].append(dict(**head,gain=g,loss=l,minimum=score,roots=",".join(map(str,states)),
                    pairs=" ".join(map(packed,pairs)),on_witness=int((score,states,pairs) in single) if single else ""))
        for kind,lo,hi,groups in binary_regimes(family,root):
            for states,pairs in groups:
                results["ratios"].append(dict(**head,kind=kind,lower=lo,upper=hi,roots=",".join(map(str,states)),
                    pairs=" ".join(map(packed,pairs))))
    return classes(family)


def add_forms(history,control,witness,scope,obs,results):
    for ordered in (False,True):
        signatures=history.solve(obs,ordered)
        single=control.solve(obs,ordered) if control else None
        for root in (None,0,1):
            options=kinds(signatures,root)
            reference=kinds(single,root) if single is not None else []
            if control:
                ensure(set(reference)<=set(options),"displayed four-state spectrum not present")
                compare_sankoff(witness,obs,ordered,root,reference)
            for j,(score,by_root) in enumerate(options,1):
                for r,states in by_root:
                    for a,b,c,d in states:
                        results["four"].append(dict(scope=scope,units=len(history.leaves),coded=len(obs),
                         costs="ordered" if ordered else "equal",start=FORMS[root] if root is not None else "free",
                         profiles=len(signatures),spectrum=j,minimum=score,root=FORMS[r],
                         from_terrestrial=a,from_emergent=b,from_submersed=c,entries=a+b+c,exits=d,
                         on_witness=int((score,by_root) in reference) if reference else ""))
def probes(p,roster,obs,baseline,results):
    for u in sorted(obs):
        reduced=classes(frontiers(p,{x:v for x,v in obs.items() if x!=u}))
        results["masked"].append(dict(unit=u,state=obs[u],changed=int(reduced!=baseline),optimal=spectrum(reduced)))
    for a,b in product(LEFT,RIGHT):
        for x,y,z in ((a,b,RUPPIA),(a,RUPPIA,b),(b,RUPPIA,a)):
            selected=[roster[v]["unit"] for v in (x,y,z)]
            answer=implication(p,selected)
            ok="ab|c" in answer["possible"]
            value=spectrum(classes(frontiers(_impose(p,selected),obs))) if ok else ""
            results["triples"].append(dict(left=x,right=y,outside=z,possible=int(ok),
                   forced=int(answer["required"]=="ab|c"),optimal=value))


def evaluate(case,selection,data,out):
    selected,roster,records=selection
    trees,witness,mode=data
    p=Profile(trees)
    if case=="chen":
        records={m:v for m,v in records.items() if roster[m]["genealogy"]=="gen.chen"}
    else:
        ensure(p.leaves==selected,"focal profile does not cover every registration")
    if witness is not None:
        p.verify(witness)
    history=Histories(p)
    control=Histories(Profile({"single":witness})) if witness is not None else None
    results=defaultdict(list)
    for study,t in trees.items():
        results["profile"].extend(dict(study=study,id=k,parent=t.parent[k],unit=t.records[k]["sample"])
                                  for k in t.pre)
    for scope in SCOPES:
        obs,detail=observations(roster,records,"author_form",scope,p.leaves)
        results["coding"].extend(detail)
        add_forms(history,control,witness,scope,obs,results)
        print(case,scope,"ordered and equal costs",len(obs),"partition checks",history.visited,flush=True)
    for field,scope in product(COLUMNS,SCOPES):
        obs,detail=observations(roster,records,field,scope,p.leaves)
        results["coding"].extend(detail)
        value=add_binary(p,witness,field,scope,obs,results)
        if field=="marine" and scope=="all":
            primary=spectrum(value)
            if case!="chen":
                probes(p,roster,obs,value,results)
    locations=Counter(r["changed"] for r in results.get("masked",[]))
    report=dict(trial=case,scope=mode,units=len(p.leaves),partitions=history.visited,primary=primary,
        parameters=108,rows={k:len(v) for k,v in results.items()},sensitive=locations[1],
        conflicts=sum(r["state"]=="" for r in results["coding"]))
    out.mkdir()
    for key,table in results.items():
        (out/(key+".tsv")).write_text(tsv(table))
    (out/"summary.json").write_text(dump(report))
    print(report,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case",action="append",choices=TRIALS)
    p.add_argument("--joint",type=Path,default=DATA/"jointfit/g10")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"marine/g10")
    args=p.parse_args()
    selection=design()
    c=None
    with TemporaryDirectory() as tmp:
        dest=args.output or Path(tmp)
        dest.mkdir(exist_ok=True,parents=True)
        for case in args.case or TRIALS:
            if case in CASES:
                if c is None:
                    c=Combined(DATA/"inference/scores/candidate.tsv.gz",DATA/"positions/g10",
                               DATA/"mobile/g10",with_loci=False)
                data=updated(c,args.joint,case,selection[0])
            else:
                data=prior(case,selection[1])
            evaluate(case,selection,data,dest/case)
            if not args.output:
                ensure(manifest(dest/case)==manifest(args.verify/case),"different marine history "+case)
                print(case,"verified",flush=True)


if __name__=="__main__":
    main()
