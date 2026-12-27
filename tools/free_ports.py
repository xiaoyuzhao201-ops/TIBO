"""Relax every supplemental placement, holding only the common tree fixed."""
import argparse
from collections import Counter, defaultdict
import csv
import io
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from optimize_spr import choose,moved,Topology
from fit_ports import export
from tibo.systematics import DATA,rows,ensure,check_file,dump,tsv
from tibo.systematics.tree import Index
from tibo.systematics.panels import PANELS,path
from tibo.locus_science import content


def initial(index,identity,n):
    labels={k:identity[r["sample"]] if r["sample"] else -i for i,(k,r) in enumerate(index.records.items(),1)}
    labels[""]=n+1
    links=defaultdict(list)
    for v in index.pre:
        k=labels[v]
        p=labels[index.parent[v]]
        links[k].append(p)
        links[p].append(k)
    ensure(len(links)==2*n and sorted(x for x in links if x>0)==list(range(1,n+2)),
           "requires an all-optima binary initial tree on the same leaves")
    return Topology(links,n+1)


def projection(folder,study,reg):
    source=list(rows(folder/(study+"-tree.tsv")))
    children=defaultdict(list)
    tips={}
    for i,r in enumerate(source,1):
        ensure(int(r["edge"])==i,"invalid edge order")
        children[int(r["parent"])].append(i)
        if r["sample"]:
            tips[r["sample"]]=i
    tips={int(r["entry"]):tips[r["anchor"]] for r in reg if r["anchor"]}
    forks={tuple(sorted(v)):p for p,v in children.items() if p}
    ensure(len(source)==len(tips)+len(forks),"anchor topology is not binary")
    return tips,forks


def restrict(t,base):
    tips,forks=base
    target={}
    for v in reversed(t.pre):
        if v>0:
            target[v]=tips.get(v)
        else:
            edges=sorted(target[c] for c in t.children[v] if target[c])
            target[v]=forks[tuple(edges)] if len(edges)==2 else next(iter(edges),None)
    ensure(target[t.root]==1,"lost the crown on the shared labels")
    for v in t.pre:
        if not target[v]:
            target[v]=target[t.parent[v]]
    return target


def reference(t,bound):
    # Internal order of outside terminals affects only the constant term.
    pieces={}
    for v in reversed(t.pre):
        pieces[v]=str(v) if v>0 else "("+",".join(pieces.pop(c) for c in t.children[v])+")"
    outside=str(bound)
    for i in range(bound-1,t.anchor-1,-1):
        outside=f"({i},{outside})"
    return pieces[t.root][:-1]+","+outside+");"


def totals(t,bound,loci,exe):
    ref=reference(t,bound)
    raw=io.StringIO()
    print(bound,file=raw)
    for k,g in loci:
        print(k,ref,g,file=raw)
    data=subprocess.run([exe],input=raw.getvalue().encode(),stdout=subprocess.PIPE,check=True).stdout
    score=[]
    for (label,_),line in zip(loci,data.decode().splitlines(),strict=True):
        key,n,same,diff,stars,total=line.split()
        ensure(key==label and int(same)+int(diff)+int(stars)==int(total),"invalid score binding")
        score.append(dict(locus=label,tips=int(n),agree=int(same),differ=int(diff),unresolved=int(stars),
                          opportunities=int(total)))
    return score


NUMBER=re.compile("[0-9]+")


def options(t,bound,loci,queries,exe):
    rank={x:i for i,x in enumerate(t.tips,1)}
    label={str(k):str(rank.get(k,k)) for k in range(1,bound+1)}
    raw=io.StringIO()
    print(bound,len(t.pre),file=raw)
    for parent,tip in t.spec:
        print(parent,rank.get(tip,0),file=raw)
    print(len(queries),*(rank[k] for k in queries),file=raw)
    for k,g in loci:
        print(k,NUMBER.sub(lambda m:label[m[0]],g),file=raw)
    data=subprocess.run([exe],input=raw.getvalue().encode(),stdout=subprocess.PIPE,check=True).stdout
    result=[]
    for x,r in zip(queries,csv.DictReader(io.StringIO(data.decode()),delimiter="\t"),strict=True):
        original,gain=int(r["original"]),int(r["gain"])
        choices=list(map(int,r["best"].split(",")))
        ensure(int(r["tip"])==rank[x] and t.pre[original-1]==t.parent[x],"invalid query binding")
        ensure(gain>=0 and choices==sorted(set(choices)) and ((original in choices)==(gain==0))
               and all(1<=e<=len(t.pre) and t.parent[t.pre[e-1]]!=t.parent[x] for e in choices),
               "invalid compressed optimum")
        result.append(dict(tip=x,best_edge=choices[0],gain=gain,original=original,best=r["best"],gap=r["gap"]))
    return result


def solve(panel,ports,positions,out,scoring,scanning):
    _,study,n,external,count=PANELS[panel]
    bound=n+external
    regfile=positions/(study+"-registry.tsv")
    source=path(panel)/"topologies.tsv.gz"
    loci=list(content(source,"locus\ttree"))
    reg=list(rows(regfile))
    by_name={r["sample"]:int(r["entry"]) for r in reg}
    queries=[int(r["entry"]) for r in sorted((r for r in reg if r["query"]),key=lambda r:int(r["query"]))]
    ensure(len(loci)==count and len(by_name)==n==len(reg) and queries and external>0,"invalid panel")
    base=projection(positions,study,reg)
    frozen=ports/panel/"tree.tsv.gz"
    orig=Index(rows(frozen))
    t=initial(orig,by_name,n)
    start=restrict(t,base)
    ensure(all(start[by_name[s]]==int(orig.records[k]["edge"]) for s,k in orig.leaf.items()),"wrong base")
    out.mkdir()
    rounds=[]
    scores=[]
    expected=None
    history=[]
    while True:
        stage=len(rounds)
        target=restrict(t,base)
        per=totals(t,bound,loci,scoring)
        score=sum(x["agree"] for x in per)
        ensure(expected is None or expected==score,"path packing gain differs from independent quartet count")
        scores.extend(dict(step=stage,**x) for x in per)
        print(panel,"step",stage,"score",score,flush=True)
        choices=options(t,bound,loci,queries,scanning)
        moves,gain,positive=choose(t,choices)
        selected={r["tip"] for r in moves}
        choices=[dict(step=stage,query=i,**r,base=start[r["tip"]],edge=target[r["tip"]],
                      move=int(r["tip"] in selected)) for i,r in enumerate(choices,1)]
        history.extend(choices)
        rounds.append(dict(step=stage,score=score,positive=positive,moved=len(moves),gain=gain,
                           ties=sum("," in x["best"] for x in choices),
                           changed=sum(start[x]!=target[x] for x in queries)))
        print(panel,rounds[-1],flush=True)
        if not gain:
            ensure(not positive and not moves,"early termination")
            break
        expected=score+gain
        t=moved(t,moves)
    export(out/"paths.tsv.gz",history)
    export(out/"scores.tsv.gz",scores)
    (out/"summary.tsv").write_text(tsv(rounds))
    (out/"solution.nwk").write_text(t.newick()+"\n")
    report=dict(method="mobile-1",panel=panel,reference=study,labels=check_file(regfile),tree=check_file(frozen),
                inputs=check_file(source),ingroup=n,exterior=external,queries=len(queries),loci=count,
                first=rounds[0]["score"],last=score,gain=score-rounds[0]["score"],scans=len(rounds),
                changes=rounds[-1]["changed"],final_ties=rounds[-1]["ties"],
                tested=len(queries)*(2*n-3)*len(rounds),moves=sum(r["moved"] for r in rounds))
    (out/"summary.json").write_text(dump(report))
    return report


def compile_program(stem,exe):
    subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",HERE/(stem+".cpp"),"-o",exe],check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--positions",type=Path,default=DATA/"positions/g10")
    p.add_argument("--ports",type=Path,default=DATA/"ports/g10")
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path,default=DATA/"mobile/g10")
    p.add_argument("--panel",action="append",choices=PANELS)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        scoring=tmp/"whole"
        scanning=tmp/"single"
        compile_program("poly_agreement",scoring)
        compile_program("poly_regraft",scanning)
        dest=a.output or tmp
        dest.mkdir(parents=True,exist_ok=True)
        for key in a.panel or PANELS:
            solve(key,a.ports,a.positions,dest/key,scoring,scanning)
            if not a.output:
                actual={f.name:check_file(f) for f in (dest/key).iterdir()}
                expected={f.name:check_file(f) for f in (a.verify/key).iterdir()}
                ensure(actual==expected,"inconsistent relocation archive "+key)
                print(key,"verified",flush=True)


if __name__=="__main__":
    main()
