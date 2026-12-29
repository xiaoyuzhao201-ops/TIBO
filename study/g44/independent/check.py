"""G44. Independent graph complements, full logical replay, and product masks."""

import argparse
import sys
from collections import defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_input import Design,LAYERS
from tibo.boundary_logic import Framework,requirements
from tibo.boundary_results import RESULTS as BASE
from tibo.early_decisions import source
from tibo.sensitivity_results import block_source,PANELS,RESULTS as SENSITIVITY
from tibo.systematics import dump,ensure,rows,tsv

def graph(frame,scope,panel):
    """Start from the stored list of conflicting endpoints, not from a proposed repair."""
    origin,name=(SENSITIVITY,"paths.tsv") if scope=="split" else (BASE,"conflicts.tsv")
    links=defaultdict(set)
    for r in rows(source(origin,name)):
        if r.get("panel","g40")!=panel or r["layer"]!=frame.layer or r["policy"]!=scope:
            continue
        x,y=((frame.id[r[a+"node"],r[a+"block"]],r[a+"action"]) for a in ("","other_"))
        ensure(x!=y and y not in links[x],"self-pair or duplicate")
        links[x].add(y)
        links[y].add(x)
    return links


def components(links):
    pending=set(links)
    while pending:
        seed=min(pending)
        reached={seed}
        queue=[seed]
        while queue:
            k=queue.pop()
            queue.extend(sorted(links[k]-reached))
            reached.update(links[k])
        pending.difference_update(reached)
        yield tuple(sorted(reached))


def options(part,links):
    """Count by direct subset tests within each connected component, including domination."""
    n=len(part)
    mask=(1<<n)-1
    lookup={k:1<<i for i,k in enumerate(part)}
    adjacent=[sum(lookup[q] for q in links[k]) for k in part]
    result=[]
    for s in range(1<<n):
        covered=s
        for i,conflicts in enumerate(adjacent):
            if s & (1<<i):
                if s&conflicts:
                    break
                covered|=conflicts
        else:
            if covered==mask:
                result.append(frozenset(k for k,b in lookup.items() if s&b))
    ensure(result,"no maximal choice")
    return result


def outside(sets):
    """Product coordinates. Bit i is the i-th complete repair in mixed-radix order."""
    size=prod(map(len,sets))
    universe=(1<<size)-1
    step=1
    yield universe
    for alternatives in sets:
        span=step*len(alternatives)
        series=universe//((1<<span)-1)
        first=((1<<step)-1)*series
        for j,choice in enumerate(alternatives):
            yield choice,first<<(j*step)
        step=span
    ensure(step==size,"incomplete product coordinates")


def affected(frame,baseline,options,scope):
    """Recount all free Boolean statuses by implications, including ancestral exclusions."""
    f=frame.closure
    denied=set()
    required=set()
    for plans in options:
        for plan in plans:
            for i,sign in plan:
                if sign=="out":
                    denied.add(i)
                else:
                    required.update(f.implied[i])
    for x in required:
        if x in f.mutex:
            denied.update(f.mutex[x]-{x})
    deny=defaultdict(set)
    undecided=set(range(len(f.edges)))-baseline.yes-baseline.no
    for j in undecided:
        for x in f.implied[j]&denied:
            deny[x].add(j)
    iterator=outside(options)
    universe=next(iterator)
    true=defaultdict(int)
    false=defaultdict(int)
    for plan,where in iterator:
        yes=set()
        no=set()
        for i,sign in plan:
            if sign=="out":
                no.add(i)
            else:
                yes.update(f.implied[i])
        for x in yes:
            if x in f.mutex:
                no.update(f.mutex[x]-{x})
        ensure(not yes&baseline.no and not no&baseline.yes and not yes&no,"bad repair combination")
        for k in yes&undecided:
            true[k]|=where
        for x in no:
            for k in deny[x]:
                false[k]|=where
    ensure(all(not (true[k]&false[k]) for k in true.keys()&false.keys()),"product collision")
    # Intersect the sets of plans that fix each formerly free member.
    changed=defaultdict(dict)
    for k in undecided:
        v=true.get(k,0)
        w=false.get(k,0)
        changed[frame.key[k][0]][k]=(v|w, v==universe or w==universe)
    original=len(frame.nodes)-len(changed)
    same=original
    different=some=never=0
    partial=defaultdict(int)
    for vals in changed.values():
        fixed=universe
        for m,always in vals.values():
            fixed&=m
            if not fixed:
                break
        if not fixed:
            never+=1
        elif fixed!=universe:
            some+=1
            partial[fixed]+=1
        elif all(always for m,always in vals.values()):
            same+=1
        else:
            different+=1
    dist={same+different-frame.base:universe}
    for bits,k in partial.items():
        current=defaultdict(int)
        for number,plans in dist.items():
            if mask:=plans&bits:
                current[number+k]|=mask
            if mask:=plans&~bits:
                current[number]|=mask
        dist=current
    ensure(sum(v.bit_count() for v in dist.values())==universe.bit_count(),"bad group distribution")
    return dict(plans=universe.bit_count(),
            min_retained=len(baseline.requirements)+sum(min(map(len,c)) for c in options),
            max_retained=len(baseline.requirements)+sum(max(map(len,c)) for c in options),
            min_new_unique=min(dist),max_new_unique=max(dist),fixed_same=same,fixed_changed=different,
            some=some,never=never)


def raw_solution(frame,res):
    """Explicit row regeneration for every split-policy plan."""
    aa=sha256()
    bb=sha256()
    n=0
    for node,b in frame.order:
        i=frame.id[node,b]
        aa.update(f"{node}\t{b}\t{int(i not in res.no)}\t{int(i not in res.yes)}\n".encode())
    for node in sorted(frame.nodes):
        group=frame.d.core(node)
        low,high,total=frame.bounds(node,res)
        k=frame.d.group(group|low)
        h=k if total==1 else frame.d.group(group|high)
        n+=int(k==h)
        bb.update(f"{node}\t{k}\t{h}\n".encode())
    return dict(retained=len(res.requirements),unique=n,new_unique=n-frame.base,forced_in=len(res.yes),
          forced_out=len(res.no),open=len(frame.key)-len(res.yes)-len(res.no),
          variables_sha256=aa.hexdigest(),members_sha256=bb.hexdigest())


def run():
    design=Design()
    frames={l:Framework(design,l) for l in LAYERS}
    total=[]
    detail=[]
    for panel in PANELS:
        matrix=requirements(block_source(panel))
        for layer,frame in frames.items():
            values=frame.demands(matrix[layer])
            for scope in (("split","all") if panel=="g40" else ("split",)):
                links=graph(frame,scope,panel)
                demands=values[scope]
                baseline=frame.closure.solve(demands,True)
                ensure(baseline.deferred==set(links),"different graph vertices")
                possible=[options(part,links) for part in components(links)]
                largest=[[s for s in terms if len(s)==max(map(len,terms))] for terms in possible]
                tag=dict(panel=panel,layer=layer,scope=scope)
                cases={}
                for name,plans in (("maximal",possible),("maximum",largest)):
                    counts=affected(frame,baseline,plans,scope)
                    total.append(dict(**tag,family=name,**counts))
                    print(tag,name,counts,flush=True)
                    cases[name]=counts
                if scope!="split":
                    continue
                explicit=[]
                for combo in product(*possible):
                    keep=baseline.requirements.union(*combo)
                    result=frame.closure.solve(keep)
                    ensure(result.feasible,"non-realizable repair")
                    missing=demands-keep
                    ensure(all(links[k]&keep for k in missing),"repair not maximal")
                    dropped=",".join(sorted("/".join(frame.literals(v)) for v in missing))
                    explicit.append(dict(panel=panel,layer=layer,dropped=dropped,
                                maximum=int(len(keep)==cases["maximum"]["max_retained"]),**raw_solution(frame,result)))
                for name,stats in cases.items():
                    vals=[r["new_unique"] for r in explicit if name=="maximal" or r["maximum"]]
                    ensure((len(vals),min(vals),max(vals))==(stats["plans"],stats["min_new_unique"],stats["max_new_unique"]),
                           "explicit and product masks differ")
                detail.extend(sorted(explicit,key=lambda x:x["dropped"]))
    return {"split.tsv":detail,"summary.tsv":total}


def main(out=None,ref=None):
    results=run() if ref is None else {k:list(rows(ref/k)) for k in ("split.tsv","summary.tsv")}
    if out:
        out.mkdir(exist_ok=False,parents=True)
    for file,lines in results.items():
        body=tsv(lines)
        if out:
            (out/file).write_text(body)
        else:
            table=list(rows(HERE/file))
            other=list(rows((HERE.parent/"results")/file))
            keys=tuple(table[0])
            normalize=lambda vals:sorted(tuple(str(r[k]) for k in keys) for r in vals)
            ensure(normalize(table)==normalize(other)==normalize(lines),"G44 discrepancy "+file)
        print(file,len(lines),sha256(body.encode()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path)
    p.add_argument("--compare",type=Path)
    args=p.parse_args()
    main(args.out,args.compare)
