"""Project stationary joint searches and eliminate unsupported resolutions.

Test each equal-score one-tip alternative. Different complete trees that
agree on every measured projection have precisely the same strict kernel.
"""
from collections import defaultdict
from pathlib import Path
import argparse
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from combined_fit import CASES,inputs,manifest
from combined_tree import Combined,project
from free_ports import moved,restrict
from replay_inference import topology,fingerprint
from extend_roster import stores,rows,DATA,Index,ensure,dump
from tibo.systematics.insertion import register,unpack,packed
from tibo.systematics.common import Profile,strict,mapped
from tibo.systematics.compare import signature


def convert(t,names):
    return Index(dict(id=str(k),parent="" if k==t.root else str(t.parent[k]),
                      sample=names[k] if k>0 else "") for k in t.pre)


def id_groups(t,materials):
    """Only canonical identities, with occurrence IDs supplying the group key."""
    groups={}
    for k in t.pre:
        if k==t.root or not t.children[k]:
            continue
        gid="tbg"+signature(v for x in t.descendants(k) for v in materials[x])
        ensure(gid not in groups,"repeated identity digest")
        groups[gid]=k
    return groups


def constraints(c,t,path=None):
    restrict(t,c.check_anchors)
    trees={"kew4":mapped(c.base,{s:c.ids[i] for i,s in c.anchor.items()})}
    maps={}
    for k,p in c.panels.items():
        local,edges=project(t,p.labels)
        if path:
            ensure((path/(k+".nwk")).read_text()==local.newick()+"\n","different induced tree")
        trees[k]=convert(local,{v:c.ids[i] for i,v in p.labels.items()})
        maps[k]=local,edges,{v:i for i,v in enumerate(local.pre,1)}
    return trees,maps


def plateaus(c,t,folder,maps):
    """Identify the complete tuple of changed source projections for each placement."""
    rounds=list(rows(folder/"rounds.tsv"))
    last=rounds[-1]
    step=int(last["step"])
    seen=set()
    ensure(len(rounds)==step+1 and last["tree"]==fingerprint(t)
           and last["positive"]==last["gain"]==last["moved"]=="0","not a recorded stationary point")
    rank={v:i for i,v in enumerate(t.pre,1)}
    extra=tied=0
    for r in rows(folder/"choices.tsv.gz"):
        if int(r["step"])!=step:
            continue
        x=int(r["tip"])
        edges=unpack(r["best"],len(t.pre))
        old=t.parent[x]
        ensure(x not in seen and x in c.queries and r["unit"]==c.ids[x] and r["gain"]=="0"
               and r["move"]=="0" and rank[old]==int(r["original"]) and rank[old] in edges
               and all(rank[k] not in edges for k in t.children[old]) and len(edges)==int(r["ties"]),
               "invalid last-step query")
        seen.add(x)
        if len(edges)==1:
            continue
        tied+=1
        extra+=len(edges)-1
        affected={}
        for k,p in c.panels.items():
            if x in p.queries:
                local,idx,index=maps[k]
                v=local.parent[p.labels[x]]
                same={index[v],*(index[y] for y in local.children[v])}
                ensure(idx[rank[old]-1] in same,"suppression mapping changed")
                affected[k]=idx,same
        cases=defaultdict(list)
        for i in sorted(edges-{rank[old]}):
            cases[tuple(0 if ixs[i-1] in same else ixs[i-1] for ixs,same in affected.values())].append(i)
        for coords,group in cases.items():
            exceptions={k:e for k,e in zip(affected,coords,strict=True) if e}
            yield dict(unit=c.ids[x],tip=x,original=rank[old],positions=packed(group),count=len(group),
                       representative=group[0],changed=int(bool(exceptions)),**{k:exceptions.get(k,"") for k in maps})
    ensure(seen==c.queries and extra==int(last["extra"]) and tied==int(last["tied"]),"missing best positions")


def profile(c,t,trees,materials):
    p=Profile(trees)
    visible=convert(t,c.ids)
    trial=Index(p.build())
    for tree in (visible,trial):
        stats=p.verify(tree)
        ensure(all(not r["extra"] for r in stats.values()),"different observed projection")
    kernel,optional,report=strict(p,trial)
    actual=id_groups(visible,materials)
    basic=id_groups(trial,materials)
    forced=id_groups(kernel,materials)
    ensure(forced.keys()<=actual.keys() and forced.keys()=={k for k,v in basic.items() if v not in optional}
           and len(forced)==report["strict_clades"],"unexpected group in strict kernel")
    report.update(displayed=len(actual),build=len(basic))
    return kernel,forced,{v:k for k,v in basic.items()},optional,report


def publish(c,folder,out,materials):
    out.mkdir()
    t=topology(folder/"solution.nwk",len(c.ids)+1,len(c.ids)+1)
    trees,maps=constraints(c,t,folder)
    alternatives=list(plateaus(c,t,folder,maps))
    if alternatives:
        stores(out/"ties.tsv.gz",alternatives)
    kernel,forced,build,optional,report=profile(c,t,trees,materials)
    groups=set(forced)
    removals=[]
    metadata=[]
    # One representative per distinct signed projection tuple (including old tip).
    for r in alternatives:
        if not r["changed"]:
            continue
        alt=moved(t,[dict(tip=r["tip"],best_edge=r["representative"])])
        others,_=constraints(c,alt)
        actual={k for k in maps if project(alt,c.panels[k].labels)[0].newick()!=maps[k][0].newick()}
        ensure(actual=={k for k in maps if r[k]},"wrong alternative projection")
        _,after,_,_,summary=profile(c,alt,others,materials)
        excluded=sorted(forced.keys()-after.keys())
        metadata.append(dict(unit=r["unit"],edge=r["representative"],digest=fingerprint(alt),
                             excluded=len(excluded),**summary))
        removals.extend(dict(id=k,unit=r["unit"],edge=r["representative"]) for k in excluded)
        groups.intersection_update(after)
    if removals:
        stores(out/"removed.tsv.gz",removals)
    where={v:k for k,v in forced.items()}
    names={k:where.get(k) or kernel.records[k]["sample"] or "tbg"+signature(
        r for x in c.ids.values() for r in materials[x]) for k in kernel.pre}
    stores(out/"kernel.tsv.gz",(dict(id=names[v],parent=names.get(kernel.parent[v],""),
                    sample=kernel.records[v]["sample"],units=kernel.n(v),kept=int(v not in where or where[v] in groups))
                                 for v in kernel.pre))
    if optional:
        stores(out/"optional.tsv.gz",(dict(id=build[k],left=a,right=b,outside=x)
                                     for k,(a,b,x) in sorted(optional.items())))
    report.update(tree=fingerprint(t),tied_units=len({r["unit"] for r in alternatives}),
                  other_positions=sum(r["count"] for r in alternatives),
                  different=sum(r["count"] for r in alternatives if r["changed"]),
                  alternatives=metadata,stable=len(groups))
    (out/"summary.json").write_text(dump(report))
    print(folder.name,report["strict_clades"],"strict",report["stable"],"stable",report["different"],
          "projection changing single-tip ties",flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    inputs(parser)
    parser.add_argument("--fits",type=Path,default=DATA/"jointfit/g10/fits")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--case",choices=CASES,action="append")
    a=parser.parse_args()
    combined=Combined(a.base,a.positions,a.mobile,with_loci=False,extent=a.extent)
    materials={k:r["materials"].split(",") for k,r in register(a.extent)[0].items()}
    with TemporaryDirectory() as tmp:
        out=a.output or Path(tmp)
        out.mkdir(parents=True,exist_ok=True)
        for case in a.case or CASES:
            publish(combined,a.fits/case,out/case,materials)
            if not a.output:
                actual=manifest(out/case)
                ensure(actual==manifest(a.fits.parent/"kernels"/case),"kernel changed")
                print(case,"verified",flush=True)


if __name__=="__main__":
    main()
