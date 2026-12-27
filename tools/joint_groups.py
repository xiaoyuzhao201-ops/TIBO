"""Contrast the stationary joint kernels with six independent placement views."""
import argparse
from collections import Counter
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from joint_kernel import constraints,convert,id_groups,inputs,topology,CASES,Combined,manifest
from extend_roster import register,stores,Universe,DATA,Index,dump,ensure,rows,read
from tibo.systematics.extensions import peer_test
from tibo.systematics.integrated import trees
from tibo.systematics.compare import signature


def projected_conflict(group,trees):
    """If one fully resolved source refutes the group, give a three-unit witness."""
    for k,t in trees.items():
        inside=[s for s in group if s in t.leaf]
        if len(inside)<2:
            continue
        a=min(inside,key=t.position.get)
        b=max(inside,key=t.position.get)
        m=t.mrca((a,b))
        if t.n(m)>len(inside):
            x=next(s for s in t.descendants(m) if s not in group)
            y,z=(a,b) if t.mrca((a,x))!=m else (b,a)
            ensure(t.mrca((y,x))!=m and t.mrca((x,z))==m,"not a binary witness")
            return (k,y,x,z)
    return ()


def prior(basis,world,views=None):
    carried={}
    pure=set()
    for label,t in (trees(basis) if views is None else views):
        ids=set()
        for k in t.pre:
            if k==t.root or not t.children[k]:
                continue
            members=frozenset(t.descendants(k))
            if label=="conditional" and t.records[k]["endpoint"]=="P":
                pure.add(k)
            ensure(k=="tbg"+signature(s for x in members for s in world.sources[x]),"original group key")
            entry=carried.setdefault(k,(members,[]))
            ensure(entry[0]==members,"prior membership conflict")
            entry[1].append(label)
            ids.add(k)
        ensure(ids,"no groups")
    return carried,pure


def examine(c,case,search,world,prior):
    fit=search/"fits"/case
    path=search/"kernels"/case
    info=read(path/"summary.json")
    t=topology(fit/"solution.nwk",len(c.ids)+1,len(c.ids)+1)
    projected,_=constraints(c,t,fit)
    actual=convert(t,c.ids)
    seen=id_groups(actual,world.sources)
    all_groups=Index(rows(path/"kernel.tsv.gz"))
    fixed=id_groups(all_groups,world.sources)
    required={k for k in fixed if all_groups.records[k]["kept"]=="1"}
    ensure(all(k==v for k,v in fixed.items()) and fixed.keys()<=seen.keys()
           and len(required)==info["stable"] and len(fixed)==info["strict_clades"],"invalid stationary kernel")
    evidence={}
    for k,(members,_) in prior.items():
        if k in required:
            evidence[k]=("forced",())
        elif k in fixed:
            evidence[k]=("tie_sensitive",())
        elif k in seen:
            evidence[k]=("displayed_optional",())
        else:
            witness=projected_conflict(members,projected)
            evidence[k]=("refuted" if witness else "absent",witness)
    return {k:frozenset(all_groups.descendants(k)) for k in required},evidence


def decisions(c,passed,pure,world,selected,prior):
    sources={r["source"] for r in rows(selected)}
    def evaluate(k,group):
        anchors=[world.units[u]["kew4"] for u in group if world.units[u]["kew4"]]
        count=len(anchors)
        node=c.base.mrca(anchors) if anchors else ""
        ensure(not node or c.base.n(node)==count,"not an anchor clade")
        root=len(group)==len(c.ids)
        screenings={} if root else {s:peer_test(world.peers[s],group,world.sample_map[s])[0]
                                  for s in ("nuclear","onekp","chen")}
        status="retained"
        if root:
            status="root"
        elif not count and k not in pure:
            status="unsupported_pure"
        elif count and node not in sources:
            status="unscreened_anchor"
        elif "crossing" in screenings.values():
            status="peer_crossing"
        record=dict(id=k,units=len(group),occurrences=sum(len(world.sources[u]) for u in group),
                    anchors=count,additions=len(group)-count,anchor=node,endpoint=("J" if count else "P"),
                    previous=",".join(prior.get(k,("",[]))[1]),
                    **{s:screenings.get(s,"") for s in ("nuclear","onekp","chen")},decision=status)
        return record,group
    group=frozenset(c.ids.values())
    k="tbg"+signature(s for u in group for s in world.sources[u])
    yield evaluate(k,group)
    for k in sorted(passed):
        yield evaluate(k,passed[k])


def select(c,basis,selected,folder,out,views=None):
    world=Universe(register(c.extent)[0],c.extent)
    previous,pure=prior(basis,world,views)
    stable=None
    projections={}
    checked={}
    for case in CASES:
        kept,report=examine(c,case,folder,world,previous)
        checked[case]=report
        projections[case]=len(kept)
        if stable is None:
            stable=kept
        else:
            stable={k:v for k,v in stable.items() if k in kept}
            ensure(all(kept[k]==v for k,v in stable.items()),"inconsistent terminal identities")
        print(case,len(stable),"remaining groups",flush=True)
    out.mkdir()
    results=list(decisions(c,stable,pure,world,selected,previous))
    stores(out/"decisions.tsv.gz",(r for r,_ in results))
    # Only the screening pass supplies candidates for the hierarchy.
    table=list(world.hierarchy([(r,g) for r,g in results if r["decision"] in ("root","retained")]))
    stores(out/"hierarchy.tsv.gz",table)
    tree=Index(table)
    final={k for k in tree.pre if tree.children[k] and k!=tree.root}
    statuses={r["id"]:r["decision"] for r,_ in results}
    ensure(final=={k for k,v in statuses.items() if v=="retained"},"lost a retained group")
    summary=Counter()
    per_view={}
    contrasts=[]
    witnesses=[]
    for k,(group,labels) in sorted(previous.items()):
        values={case:report[k][0] for case,report in checked.items()}
        if "refuted" in values.values():
            status="refuted"
        elif "absent" in values.values():
            status="absent"
        elif "tie_sensitive" in values.values():
            status="tie_sensitive"
        elif "displayed_optional" in values.values():
            status="displayed_optional"
        else:
            status=statuses[k]
        for case,report in checked.items():
            if report[k][1]:
                study,y,x,z=report[k][1]
                witnesses.append(dict(id=k,case=case,study=study,inside=y,intruder=x,other=z))
        ensure((status=="retained")== (k in final),"misclassified prior group")
        contrasts.append(dict(id=k,units=len(group),previous=",".join(labels),**values,result=status))
        summary[status]+=1
        for key in labels:
            per_view.setdefault(key,Counter())[status]+=1
    stores(out/"comparisons.tsv.gz",contrasts)
    if witnesses:
        stores(out/"witnesses.tsv.gz",witnesses)
    report=dict(method="joint-kernel-1",basis=basis,forced=projections,shared=len(stable),
                screening=Counter(r["decision"] for r,_ in results if r["decision"]!="root"),
                groups=len(final),pure=len(pure&final),additional=len(final-previous.keys()),witnesses=len(witnesses),
                known=summary,prior=per_view)
    (out/"summary.json").write_text(dump(report))
    print(dump(report),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    inputs(parser)
    parser.add_argument("--folder",type=Path,default=DATA/"jointfit/g10")
    parser.add_argument("--selected",type=Path,default=DATA/"inference/hierarchy.tsv.gz")
    parser.add_argument("--basis",default="g10")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    ensure(args.extent is None,"use catalogue_pipeline for alternate views")
    c=Combined(args.base,args.positions,args.mobile,with_loci=False)
    with TemporaryDirectory() as tmp:
        dest=args.output or Path(tmp)/"comparison"
        select(c,args.basis,args.selected,args.folder,dest)
        if not args.output:
            ensure(manifest(dest)==manifest(args.folder/"comparison"),"joint classification differs")
            print("verified")
