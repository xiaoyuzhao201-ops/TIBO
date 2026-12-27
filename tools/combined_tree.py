"""Label-free, reversible projections used by the cross-study terminal search."""
from collections import defaultdict
from dataclasses import dataclass
from math import comb,gcd,lcm
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent)]
from free_ports import NUMBER, Topology, projection, restrict
from replay_inference import topology
from tibo.systematics import DATA, rows, ensure, check_file
from tibo.systematics.insertion import PRIMARY,register
from tibo.systematics.panels import PANELS,path
from tibo.systematics.tree import Index
from tibo.locus_science import content


class Builder:
    """Allocate negative internal keys. The exterior is the final positive key."""
    def __init__(self):
        self.adj=defaultdict(list)
        self.k=0

    def join(self,left,right):
        if not (left and right):
            return left or right
        self.k-=1
        for x in (left,right):
            self.adj[x].append(self.k)
            self.adj[self.k].append(x)
        return self.k

    def finish(self,root,n):
        ensure(root<0 and -self.k==n-1 and all(i in self.adj for i in range(1,n+1)),
               "expected a binary crown with consecutive leaf indices")
        self.adj[n+1].append(root)
        self.adj[root].append(n+1)
        return Topology(dict(self.adj),n+1)


def project(t,labels):
    """Restrict and relabel a topology and map *all* original edges to the restriction.

    An edge subtending no retained labels maps to the stem of the first
    nonempty ancestor. Chains with a single active child map to one edge.
    """
    b=Builder()
    target={}
    for v in reversed(t.pre):
        if v>0:
            target[v]=labels.get(v)
        else:
            x,y=t.children[v]
            target[v]=b.join(target[x],target[y])
    result=b.finish(target[t.root],len(labels))
    rank={k:j for j,k in enumerate(result.pre,1)}
    for v in t.pre:
        target[v]=rank[target[v]] if target[v] else target[t.parent[v]]
    return result,[target[v] for v in t.pre]


def variable_counts(loci,queries,n,bound):
    """Count opportunities involving a query and at most one exterior."""
    result=0
    for _,gene in loci:
        ids=list(map(int,NUMBER.findall(gene)))
        ensure(len(ids)==len(set(ids)) and min(ids)>0 and max(ids)<=bound,"invalid locus index")
        inside=sum(i<=n for i in ids)
        fixed=inside-sum(i in queries for i in ids)
        result+=comb(inside,4)-comb(fixed,4)+(len(ids)-inside)*(comb(inside,3)-comb(fixed,3))
    ensure(result>0,"no variable observations")
    return result


def balance(panels,model):
    ensure(model in ("pooled","balanced"),"unknown weighting")
    if model=="pooled":
        return dict.fromkeys(panels,1)
    common=lcm(*(p.scale for p in panels.values()))
    out={k:common//p.scale for k,p in panels.items()}
    ensure(gcd(*out.values())==1,"weights have an unnecessary common factor")
    return out


@dataclass
class Panel:
    name:str
    labels:dict           # Global leaf number -> study entry (starting at 1)
    queries:set           # Global leaf numbers
    bound:int
    loci:list
    scale:int
    archive:dict

    @classmethod
    def read(cls,name,folder,mobile,numbers,anchor,query,with_loci):
        _,ref,n,ex,count=PANELS[name]
        file=folder/(ref+"-registry.tsv")
        reg=list(rows(file))
        labels={numbers[r["unit"]]:int(r["entry"]) for r in reg}
        queries={numbers[r["unit"]] for r in reg if r["query"]}
        ensure(len(labels)==len(reg)==n and set(labels.values())==set(range(1,n+1))
               and queries==query&labels.keys() and queries,"wrong supplemental registry")
        ensure(all(r["anchor"]==anchor.get(numbers[r["unit"]],"") for r in reg),"anchor link mismatch")
        solution=mobile/name/"solution.nwk"
        local=topology(solution,n+1,n+1)
        tip,forks=projection(folder,ref,reg)
        edges=folder/(ref+"-tree.tsv")
        raw={int(r["edge"]):r["node"] for r in rows(edges)}
        source=path(name)/"topologies.tsv.gz"
        loci=list(content(source,"locus\ttree")) if with_loci else []
        ensure(not with_loci or len(loci)==count,"incomplete study")
        scale=variable_counts(loci,{labels[i] for i in queries},n,n+ex) if with_loci else 0
        out=cls(name,labels,queries,n+ex,loci,scale,
                {p.name:check_file(p) for p in (file,solution,edges,source)})
        out.initial=local
        out.anchor_projection=restrict(local,(tip,forks))
        out.node=raw
        return out

    def contribute(self,builder,unassigned,chains):
        """Read side subtrees from crown to stem in the restricted start tree."""
        keep=self.queries & unassigned
        keys={s:i for i,s in self.labels.items()}
        visible=set(keys)-{self.labels[k] for k in self.queries-keep}
        dense={i:j for j,i in enumerate(sorted(visible),1)}
        sub={}
        tips=self.initial
        for v in reversed(tips.pre):
            if v>0:
                sub[v]=(keys[v] if keys[v] in keep else None,keys[v] not in self.queries)
                continue
            (left,a),(right,b)=(sub[c] for c in tips.children[v])
            if a or b:
                if left or right:
                    ensure(a!=b and not (left and right),"mixed side subtree")
                    chains[self.node[self.anchor_projection[v]]].append(left or right)
                sub[v]=(None,True)
            else:
                sub[v]=(builder.join(left,right),False)
        unassigned.difference_update(keep)
        return ({keys[i]:d for i,d in dense.items()},project(tips,dense)[0].newick())


class Combined:
    def __init__(self,base,positions,mobile,with_loci=True,*,extent=None):
        self.files={"base":check_file(base)}
        self.base=Index(rows(base))
        units,_=register(extent)
        self.extent=extent
        self.ids=dict(enumerate(sorted(units),1))
        numbers={u:i for i,u in self.ids.items()}
        self.anchor={i:units[u]["kew4"] for i,u in self.ids.items() if units[u]["kew4"]}
        self.queries=set(self.ids)-self.anchor.keys()
        self.leaves={s:i for i,s in self.anchor.items()}
        ensure(set(self.leaves)==self.base.leaf.keys() and len(self.leaves)==len(self.anchor),"wrong G10 base")
        self.panels={name:Panel.read(name,positions,mobile,numbers,self.anchor,self.queries,with_loci)
                     for name in PRIMARY}
        ensure(set.union(*(p.queries for p in self.panels.values()))==self.queries,"missing study")
        self.raw={k:i for i,k in enumerate(self.base.pre,1)}
        self.check_anchors=({self.leaves[k]:self.raw[v] for k,v in self.base.leaf.items()},
                            {tuple(sorted(self.raw[x] for x in self.base.children[v])):self.raw[v]
                             for v in self.base.pre if self.base.children[v]})

    def initial(self,start):
        ensure(start in ("forward","reverse"),"invalid start")
        b=Builder()
        left=self.queries.copy()
        chains=defaultdict(list)
        verify=[]
        for k in (PRIMARY if start=="forward" else reversed(PRIMARY)):
            verify.append(self.panels[k].contribute(b,left,chains))
        ensure(not left and chains.keys()<=self.raw.keys(),"incomplete starting tree")
        sub={}
        for v in reversed(self.base.pre):
            if self.base.children[v]:
                root=b.join(*(sub[c] for c in self.base.children[v]))
            else:
                root=self.leaves[self.base.records[v]["sample"]]
            for branch in chains.get(v,()):
                root=b.join(root,branch)
            sub[v]=root
        full=b.finish(sub[self.base.root],len(self.ids))
        restrict(full,self.check_anchors)
        for labels,expected in verify:
            ensure(project(full,labels)[0].newick()==expected,"starting restriction changed")
        return full
