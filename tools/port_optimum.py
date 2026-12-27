"""Exact optimal partitions on a single edge. Port 0 orients all output clades."""
from collections import defaultdict
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from tibo.systematics import ensure


def compile_solver(output,sanitize=False):
    flags=["-O1","-g","-fsanitize=address,undefined"] if sanitize else ["-O3"]
    subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-Werror",*flags,
                    str(HERE/"port_solver.cpp"),"-o",output],check=True)


def direct(n,arcs,counts):
    """Re-score a canonical traceback by the split it displays on each quartet."""
    active=set()
    todo=[(1<<n)-2]
    while todo:
        s=todo.pop()
        ensure(s not in active,"duplicated child in traceback")
        active.add(s)
        if arcs[s]:
            todo.extend(arcs[s][0])
    ensure(len(active)==2*n-3,"unresolved tree")
    internal=[s for s in active if 1<s.bit_count()<n-1]
    score=0
    for quartet,values in zip(combinations(range(n),4),counts,strict=True):
        a,b,c,d=[1<<v for v in quartet]
        mask=a|b|c|d
        side=next((s&mask for s in internal if (s&mask).bit_count()==2),None)
        ensure(side is not None,"no displayed quartet")
        if side&a==0:
            side^=mask
        score+=values[0 if side&b else 1 if side&c else 2]
    return score


class Optimum:
    def __init__(self,stream):
        h=list(map(int,next(stream).split()))
        self.edge,n,ceiling,bound,visited,kept,partitions,best,k=h
        self.n=n
        self.ceiling=ceiling
        self.loss=best
        self.score=ceiling-best
        self.diagnostics=dict(incumbent_loss=bound,visited=visited,not_pruned=kept,partitions=partitions)
        ensure(0<=best<=bound<=ceiling and 2*n-3<=k<=kept<=visited,"invalid dimensions or optimum")
        arcs={}
        count={}
        loss={}
        root=(1<<n)-2
        for _ in range(k):
            v,c,size,*pairs=map(int,next(stream).split())
            ensure(v and (v&root)==v and v not in arcs and 0<=c<=best and len(pairs)==size*2,
                   "wrong optimal state")
            options=list(zip(pairs[::2],pairs[1::2],strict=True))
            if options:
                ensure(all(a&b==0 and a|b==v and a in arcs and b in arcs
                           and loss[a]+loss[b]<=c for a,b in options),"unresolved transition")
                ensure(len({min(a,b) for a,b in options})==size,"duplicate partition")
                count[v]=sum(count[a]*count[b] for a,b in options)
            else:
                ensure(v.bit_count()==1 and not c,"invalid leaf")
                count[v]=1
            arcs[v]=options
            loss[v]=c
        ensure(v==root and loss[v]==best,"wrong root state")
        self.root=root
        self.trees=count[root]
        contexts=defaultdict(int,{root:1})
        uses={}
        for v in reversed(arcs):
            uses[v]=contexts[v]*count[v]
            ensure(0<uses[v]<=self.trees,"bad split multiplicity")
            for a,b in arcs[v]:
                contexts[a]+=contexts[v]*count[b]
                contexts[b]+=contexts[v]*count[a]
        ensure(sum(uses.values())==(2*n-3)*self.trees,"incomplete optimal ledger")
        self.arcs=arcs
        self.losses=loss
        self.uses={v:x for v,x in uses.items() if 1<v.bit_count()<n-1}
        self.forced={v for v,x in self.uses.items() if x==self.trees}

    def audit(self,counts):
        ensure(len(counts)==comb(self.n,4) and sum(max(v[:3]) for v in counts)==self.ceiling and
               direct(self.n,self.arcs,counts)==self.score,"independent quartet score disagrees")

    def ledger(self):
        for m,options in self.arcs.items():
            for a,b in options:
                yield dict(edge=self.edge,mask=m,left=a,right=b,subtotal=self.losses[m],
                           in_trees=self.uses.get(m,self.trees))

    def stage(self,v):
        return "F" if v in self.forced else "C" if v in self.uses else "-"
