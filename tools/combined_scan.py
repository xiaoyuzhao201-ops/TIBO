"""Exact one-terminal score on overlapping incomplete study projections."""
from array import array
from collections import Counter,defaultdict
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from combined_tree import project,NUMBER
from free_ports import totals
from tibo.systematics import ensure
from tibo.systematics.insertion import packed


def local_scan(t,panel,many,exe):
    """Request dense signed deltas only for tips measured in more than one study."""
    keys=sorted(panel.queries,key=lambda k:(k not in many,k))
    count=len(panel.queries & many)
    rank={x:i for i,x in enumerate(t.tips,1)}
    labels={str(i):str(rank.get(i,i)) for i in range(1,panel.bound+1)}
    local={i:panel.labels[i] for i in keys}
    raw=io.StringIO()
    print(panel.bound,len(t.pre),file=raw)
    for parent,tip in t.spec:
        print(parent,rank.get(tip,0),file=raw)
    print(len(keys),*(rank[k] for k in local.values()),file=raw)
    for locus,g in panel.loci:
        print(locus,NUMBER.sub(lambda m:labels[m[0]],g),file=raw)
    matrix={i:array("q",[0]) for i in keys[:count]}
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"scores.tsv"
        args=[exe]+(["--prefix",str(count),"--table",path] if count else [])
        stdout=subprocess.check_output(args,input=raw.getvalue().encode()).decode()
        if count:
            with path.open() as f:
                for index,line in zip(range(1,len(t.pre)+1),f,strict=True):
                    pos,*numbers=map(int,line.split())
                    ensure(index==pos,"signed score rows out of order")
                    for col,number in zip(matrix.values(),numbers,strict=True):
                        col.append(number)
    answer={}
    positions={v:index for index,v in enumerate(t.pre,1)}
    for x,r in zip(keys,csv.DictReader(io.StringIO(stdout),delimiter="\t"),strict=True):
        entry=local[x]
        initial=int(r["original"])
        parent=t.parent[entry]
        gain=int(r["gain"])
        top=list(map(int,r["best"].split(",")))
        ensure(int(r["tip"])==rank[entry] and t.pre[initial-1]==parent and gain>=0
               and top==sorted(set(top)) and bool(top) and (initial in top)==(gain==0)
               and all(1<=e<=len(t.pre) and t.parent[t.pre[e-1]]!=parent for e in top),
               "wrong local scoring frame")
        # Both children of the old parent correspond to its stem after suppression.
        if gain==0:
            top.extend(positions[c] for c in t.children[parent])
        if x in matrix:
            vector=matrix[x]
            ensure(vector[initial]==0 and max(vector[1:])==gain
                   and set(top)=={j for j,v in enumerate(vector) if j and v==gain},"invalid study scores")
        answer[x]=(gain,top,matrix.get(x))
    return answer


class Projection:
    def __init__(self,tree,panel,many,scoring,scanning,cache):
        self.tree,self.edges=project(tree,panel.labels)
        self.groups=defaultdict(list)
        for index,pos in enumerate(self.edges,1):
            self.groups[pos].append(index)
        self.projection=self.tree.newick()
        last=cache.get(panel.name)
        if not last or last[0]!=self.projection:
            scores=totals(self.tree,panel.bound,panel.loci,scoring)
            options=local_scan(self.tree,panel,many,scanning)
            last=cache[panel.name]=self.projection,scores,options
        _,self.scores,self.options=last


def study_counts(panels):
    return Counter(i for p in panels.values() for i in p.queries)


def scan(tree,panels,scoring,scanning,cache):
    many={k for k,n in study_counts(panels).items() if n>1}
    return {key:Projection(tree,p,many,scoring,scanning,cache) for key,p in panels.items()}


def best(x,weights,views,omitted,materialize=False):
    """Return all joint best edges including tied topologies, with deltas by source."""
    selected=[(k,weights[k],v,v.options[x]) for k,v in views.items() if x in v.options]
    if len(selected)==1:
        k,w,view,(value,options,vector)=selected[0]
        ensure(vector is None,"unexpected single-study column")
        candidates=sorted(j for pos in options for j in view.groups[pos] if j not in omitted)
        return value*w,candidates,{k:value},None
    ensure(selected,"unobserved terminal")
    scores=None
    for k,w,v,(_,_,vector) in selected:
        if scores is None:
            scores=[w*vector[i] for i in v.edges]
        else:
            scores=[s+w*vector[i] for s,i in zip(scores,v.edges,strict=True)]
    # The omitted pair has zero gain and the original stem is still available.
    gain=max(scores)
    candidates=[j for j,n in enumerate(scores,1) if n==gain and j not in omitted]
    ensure(candidates and all(scores[i-1]==0 for i in omitted),"suppression changed a score")
    delta={k:vector[v.edges[candidates[0]-1]] for k,_,v,(_,_,vector) in selected}
    return gain,candidates,delta,scores if materialize else None


def proposals(tree,queries,weights,views):
    rank={k:i for i,k in enumerate(tree.pre,1)}
    for x in sorted(queries):
        old=tree.parent[x]
        remove={rank[k] for k in tree.children[old]}
        gain,locations,delta,_=best(x,weights,views,remove)
        ensure(gain>=0 and gain==sum(weights[k]*v for k,v in delta.items())
               and locations and (rank[old] in locations)==(gain==0),"wrong combined optimum")
        yield dict(tip=x,original=rank[old],gain=gain,best_edge=locations[0],ties=len(locations),
                   best=packed(locations),**{k:delta.get(k,"") for k in views})
