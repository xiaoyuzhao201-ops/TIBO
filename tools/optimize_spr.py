"""Deterministic batches of terminal relocations and nearest-neighbour interchanges.

A proposal occupies the entire path from its old parent through the target
edge (including both endpoints). Paths in a batch have disjoint vertices.
Alternate with NNI, recounting the full objective after every transition.
"""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from regraft import run,compile_cpp,Topology,adjacency,ensure
from replay_inference import ARCHIVE,GENES,read_genes,score,score_table,PIVOT,fingerprint
from tibo.systematics import rows,tsv,check_file,dump


def path(tree,s,edge):
    v=tree.pre[edge-1]
    u=tree.parent[v]
    ensure(s not in (u,v),"trivial relocation")
    branch=set()
    p=s
    while p!=tree.anchor:
        branch.add(p)
        p=tree.parent[p]
    branch.add(p)
    if v in branch:
        return walk(tree,s,u)
    # Climb from the more distal endpoint to the common ancestor.
    a=[]
    k=v
    while k not in branch:
        a.append(k)
        k=tree.parent[k]
    return a+walk(tree,s,k)


def walk(tree,k,top):
    while_path=[k]
    while k!=top:
        k=tree.parent[k]
        while_path.append(k)
    return while_path


def choose(t,tests):
    """Maximum-weight vertex-disjoint packing of the supplied paths."""
    by_top=defaultdict(list)
    candidates=[]
    for r in tests:
        if not r["gain"]:
            continue
        x=r["tip"]
        segment=path(t,t.adj[x][0],r["best_edge"])
        top=segment[-1]
        candidates.append((r,segment))
        by_top[top].append((r,segment))
    best={}
    bonus={}
    choice={}
    for v in reversed([t.anchor,*t.pre]):
        children=t.children[v] if v!=t.anchor else [t.root]
        initial=sum(best[c] for c in children)
        extra=0
        for r,segment in by_top[v]:
            net=r["gain"]-sum(bonus[k] for k in segment[:-1])
            if net>extra:
                choice[v]=(r,segment)
                extra=net
        best[v]=initial+extra
        bonus[v]=extra
    occupied=set()
    moved=[]
    for v in [t.anchor,*t.pre]:
        if v not in occupied and v in choice:
            r,segment=choice[v]
            ensure(occupied.isdisjoint(segment),"overlapping paths")
            occupied.update(segment)
            moved.append(r)
    ensure(sum(x["gain"] for x in moved)==best[t.anchor],"path packing mismatch")
    return moved,best[t.anchor],len(candidates)


def moved(tree,changes):
    adj={k:list(v) for k,v in tree.adj.items()}
    for r in changes:
        tip=r["tip"]
        old,=adj[tip]
        v=tree.pre[r["best_edge"]-1]
        u=tree.parent[v]
        ensure(u in adj[v] and old not in (u,v),"overlap in placement edges")
        a,b=[x for x in adj[old] if x!=tip]
        for child,remove,add in ((a,old,b),(b,old,a),(v,u,old),(u,v,old)):
            adj[child][adj[child].index(remove)]=add
        adj[old]=[tip,u,v]
    return Topology(adj,tree.anchor)


def load_table(p):
    return [{k:int(v) if v else None for k,v in r.items()} for r in rows(p)]


def save(path,value):
    data=value.encode("ascii") if isinstance(value,str) else value
    if path.exists():
        ensure(path.read_bytes()==data,"changed result "+str(path))
        return
    tmp=path.with_suffix(path.suffix+".part")
    tmp.write_bytes(data)
    tmp.replace(path)


def visible(t,table,ingroup):
    if not ingroup:
        return table
    from partition_search import splits
    _,code=splits(t)
    crown,=[v for v,m in code.items() if m==(1<<ingroup)-1]
    ensure(crown in table and t.anchor>ingroup,"required split missing")
    return {k:v for k,v in table.items() if k!=crown}


def solve(start,genes,binary,agreement,out,initial=None,limit=80,verify=False,pivot=PIVOT,ingroup=0):
    out.mkdir(exist_ok=True)
    t=Topology(adjacency(start.read_text()),pivot)
    baseline=score(t,agreement,genes)
    previous=baseline[0]
    initial_score=previous
    save(out/"inputs.json",dump(dict(initial=check_file(start),genes=sha256(genes).hexdigest(),
        anchor=pivot,score=previous,total=baseline[1],algorithm="terminal-paths-1",**({"ingroup":ingroup} if ingroup else {}))))
    all_tips=list(range(1,t.n+1))
    queries=all_tips
    for j in range(limit):
        label=f"round-{j:03d}"
        ledger=out/(label+".tsv.gz")
        h=fingerprint(t)
        config=dict(round=j,before=h,score=previous,tested=len(queries),full=queries==all_tips)
        save(out/(label+".input.json"),dump(config))
        save(out/(label+".nwk"),t.newick()+"\n")
        if ledger.exists() and not verify:
            tests=load_table(ledger)
        else:
            if j==0 and initial:
                tests=load_table(initial)
            else:
                tests=run(t,queries,genes,binary,block=min(21000,24000000//len(queries)),ingroup=ingroup)
            save(ledger,gzip.compress(tsv(tests).encode("ascii"),compresslevel=6,mtime=0))
        ensure([r["tip"] for r in tests]==queries,"unexpected search set")
        for r in tests:
            ensure(t.adj[r["tip"]][0]==t.pre[r["original_edge"]-1],"different parent")
        batch,gain,count=choose(t,tests)
        config.update(improvable=count,selected=[r["tip"] for r in batch],gain=gain,
                      tied=sum(r["best_count"]>1 for r in tests),interchanges=[])
        print(label,"tested",len(queries),"improvable",count,"selected",len(batch),"gain",gain,flush=True)
        if batch:
            t=moved(t,batch)
            previous+=gain
            save(out/(label+".placed.nwk"),t.newick()+"\n")
        # Direct verification also detects interactions between paths.
        for i in range(6):
            actual,total,values,table=score(t,agreement,genes)
            ensure(actual==previous and total==baseline[1],"recount disagrees with predicted movement")
            table=visible(t,table,ingroup)
            moves,nn,active=t.select(table)
            if not moves or i==5:
                break
            ids={k:j for j,k in enumerate(t.edges)}
            config["interchanges"].append(dict(score=actual,gain=nn,active=active,
                edges=[[ids[k],c] for k,c in moves]))
            print("nni",i,active,len(moves),nn,flush=True)
            t=t.changed(moves)
            previous+=nn
        config.update(after=fingerprint(t),now=actual,improvable_nni=active)
        save(out/(label+".json"),dump(config))
        save(out/(label+".scores.tsv"),score_table(values))
        if not batch and not config["interchanges"] and queries==all_tips:
            save(out/"solution.nwk",t.newick()+"\n")
            save(out/"summary.json",dump(dict(score=actual,improvement=actual-initial_score,total=total,
                 sweeps=j+1,terminal_ties=config["tied"],nni_ties=sum(max(y,z)==x for x,y,z,n in table.values()))))
            print("terminal and NNI stationary",actual,"of",total,flush=True)
            return
        # Revisit every profitable terminal, then require another full census.
        active_set=[r["tip"] for r in tests if r["gain"]]
        queries=active_set if batch and len(active_set)>8 and (j+1)%5 else all_tips
    raise ValueError("maximum sweeps, rerun with a larger limit")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--tree",type=Path,default=ARCHIVE/"joint8/solution.nwk")
    p.add_argument("--genes",type=Path,default=GENES)
    p.add_argument("--initial-scan",type=Path)
    p.add_argument("--pivot",type=int,default=PIVOT)
    p.add_argument("--ingroup",type=int,default=0)
    p.add_argument("--limit",type=int,default=80)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    ensure(not a.verify or not a.initial_scan,"a verification must recompute the first scan")
    with TemporaryDirectory() as d:
        binary=Path(d)/"regraft"
        other=Path(d)/"agreement"
        compile_cpp(binary)
        subprocess.run(["c++","-std=c++17","-O3",str(HERE/"agreement.cpp"),"-o",str(other)],check=True)
        solve(a.tree,read_genes(a.genes),binary,other,a.out,a.initial_scan,a.limit,a.verify,a.pivot,a.ingroup)
