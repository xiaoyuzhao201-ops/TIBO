"""Compatibility of rooted trees with partially overlapping samples.

Aho et al. (1981), doi:10.1137/0210030.  In the restriction to V, an input
tree connects exactly the members of each child below the MRCA of its
present leaves. We use these cliques implicitly, without listing triples.
A split chosen by BUILD is a witness. It need not be entailed by the data.
"""
from collections import defaultdict
from itertools import combinations
from . import ensure
from .compare import signature
from .tree import Index


class Incompatible(ValueError):
    def __init__(self,items):
        self.items=tuple(sorted(items))
        super().__init__("connected Aho graph: "+str(len(items))+" units, including "+str(self.items[:3]))


class Union:
    def __init__(self,items):
        self.parent={x:x for x in items}

    def find(self,x):
        d=self.parent
        while x!=d[x]:
            d[x]=d[d[x]]
            x=d[x]
        return x

    def join(self,x,y):
        a,b=self.find(x),self.find(y)
        if a!=b:
            self.parent[b]=a

    def components(self):
        parts=defaultdict(set)
        for x in self.parent:
            parts[self.find(x)].add(x)
        return sorted((frozenset(v) for v in parts.values()),key=min)


def mapped(tree, labels):
    """Replace the original end labels by injective, auditable shared unit IDs."""
    ensure(tree.leaf.keys()==labels.keys() and len(set(labels.values()))==len(labels),
           "unit alias must be injective in every tree")
    return Index(dict(id=k,parent=tree.parent[k],sample=labels.get(tree.records[k]["sample"],""))
                 for k in tree.pre)


def pairwise_constraints(trees):
    """Simultaneous pairwise veto. Never assume that passing it proves joint compatibility."""
    from .compare import Crossings
    for s,t in combinations(trees,2):
        left,right=trees[s],trees[t]
        shared={k:k for k in left.leaf if k in right.leaf}
        a=left.projected_splits(shared)
        b=right.projected_splits(shared)
        compare=Crossings(b)
        for x,branches in a.items():
            for y,other in compare.conflicts(x).items():
                yield dict(left=s,right=t,common=len(shared),
                    left_path=",".join(branches),right_path=",".join(other),
                    inside=min(x&y),left_only=min(x-y),right_only=min(y-x))


def prune(trees,conflicts):
    exclusions=defaultdict(set)
    for r in conflicts:
        for side in ("left","right"):
            exclusions[r[side]].update(r[side+"_path"].split(","))
    pruned={s:Index(t.contraction(t.records.keys()-exclusions[s])) for s,t in trees.items()}
    return pruned,dict(exclusions)


class Profile:
    """A feasible tree must refine each source after restriction to the source's tips."""
    def __init__(self,trees):
        ensure(trees,"no constraints")
        self.trees=trees
        self.leaves=frozenset().union(*(t.leaf.keys() for t in trees.values()))
        # (leaf -> child within each ancestor) for evaluating many restrictions.
        self.paths=[]
        for t in trees.values():
            self.paths.append({x:tuple(t.path(k)) for x,k in t.leaf.items()})

    def cliques(self,items):
        for paths in self.paths:
            labels=[x for x in items if x in paths]
            if len(labels)<3:
                continue
            pivot=paths[labels[0]]
            i=len(pivot)-1
            for x in labels[1:]:
                path=paths[x]
                i=min(i,len(path)-1)
                while pivot[i]!=path[i]:
                    i-=1
            buckets=defaultdict(list)
            for x in labels:
                buckets[paths[x][i+1]].append(x)
            yield from (group for group in buckets.values() if len(group)>1)

    def parts(self,items,requirement=()):
        u=Union(items)
        for group in self.cliques(items):
            a=group[0]
            for b in group[1:]:
                u.join(a,b)
        if requirement:
            a,b,c,fan=requirement
            if a in items and b in items and c in items:
                if not fan:
                    u.join(a,b)
                elif len({u.find(a),u.find(b),u.find(c)})<3:
                    u.join(a,b)
                    u.join(b,c)
        result=u.components()
        if len(result)==1 and len(items)>1:
            raise Incompatible(items)
        return result

    def build(self,requirement=()):
        if requirement:
            a,b,c,fan=requirement
            ensure(len({a,b,c})==3 and {a,b,c}<=self.leaves and type(fan) is bool,"bad triplet")
        work=[(self.leaves,"")]
        while work:
            items,parent=work.pop()
            key="tbs"+signature(items)
            yield dict(id=key,parent=parent,sample=min(items) if len(items)==1 else "")
            if len(items)>1:
                work.extend((part,key) for part in reversed(self.parts(items,requirement)))

    def verify(self,tree):
        ensure(tree.leaf.keys()==self.leaves,"joint coverage")
        result={}
        for s,t in self.trees.items():
            labels={k:k for k in t.leaf}
            required=t.projected_splits(labels)
            actual=tree.projected_splits(labels)
            ensure(required.keys()<=actual.keys(),"failed to display "+s)
            result[s]=dict(tips=len(labels),required=len(required),extra=len(actual)-len(required))
        return result
def strict(profile,tree,restrictions=()):
    """Return the intersection of clusters over all compatible supertrees.

    tree must be the unconstrained BUILD tree of profile. Consider two of its
    sibling components A,B. To refute xy|z for x,y in A and z in B, we can
    restrict our attention to A union B. Any solution on that set extends
    to this step by making it one child and leaving all other components
    untouched. Restriction cannot add edges between A and B.
    If x and y split, a fan is feasible. If each side stays connected,
    the split is forced. Otherwise recurse on their smaller components.
    An edge is optional exactly when at least one of its defining triples
    is not required. Store a counterexample for each such edge.
    """
    from math import comb
    optional={}
    ensure(all(set(items)<=tree.leaf.keys() for items,_ in restrictions),"unknown focal units")
    checked=forced=flexible=unresolved=0
    task=[]
    def note(parts,opposite,root,report):
        if len(parts)<2 or not opposite:
            return
        z=min(opposite)
        # Each clade occupies an interval. Any interval meeting two colours
        # contains a change of colour among its remaining consecutive tips.
        items=sorted(((tree.position[x],i,x) for i,p in enumerate(parts) for x in p))
        for (_,i,x),(_,j,y) in zip(items,items[1:]):
            if i==j:
                continue
            k=tree.mrca((x,y))
            while k!=tree.parent[root]:
                report.setdefault(k,(x,y,z))
                k=tree.parent[k]

    for k in tree.pre:
        children=tree.children[k]
        if not children:
            continue
        domains={child:frozenset(tree.descendants(child)) for child in children}
        ensure(set(domains.values())==set(profile.parts(frozenset(tree.descendants(k)))),
               "expected the unconstrained BUILD tree")
        unresolved+=comb(tree.n(k),3)-sum(comb(tree.n(v),3)+comb(tree.n(v),2)*(tree.n(k)-tree.n(v))
                                         for v in children)
        for a,b in combinations(children,2):
            x,y=domains[a],domains[b]
            if len(children)==2:
                forced+=comb(len(x),2)*len(y)+comb(len(y),2)*len(x)
            elif len(x)+len(y)>2:
                task.append((x,y,a,b))

    while task:
        x,y,a,b=task.pop()
        checked+=1
        size=comb(len(x),2)*len(y)+comb(len(y),2)*len(x)
        parts=profile.parts(x|y)
        if len(parts)==2:
            ensure(set(parts)=={x,y},"restriction connected disjoint components")
            forced+=size
            continue
        xs=[p for p in parts if p<=x]
        ys=[p for p in parts if p<=y]
        ensure(len(xs)+len(ys)==len(parts),"invalid restricted component")
        note(xs,y,a,optional)
        note(ys,x,b,optional)
        for items,report in restrictions:
            note([p & items for p in xs],y & items,a,report)
            note([p & items for p in ys],x & items,b,report)
        flexible+=(comb(len(x),2)-sum(comb(len(z),2) for z in xs))*len(y)
        flexible+=(comb(len(y),2)-sum(comb(len(z),2) for z in ys))*len(x)
        task.extend((p,q,a,b) for p in xs for q in ys if len(p)+len(q)>2)

    ensure(forced+flexible+unresolved==comb(len(tree.tips),3),"bad partition of triplets")
    kernel=Index(tree.contraction(tree.records.keys()-optional.keys()))
    return kernel,optional,dict(checked=checked,forced=forced,flexible=flexible,unresolved=unresolved,
                                optional_clades=len(optional),strict_clades=sum(1 for k in kernel.pre if k!=kernel.root and kernel.children[k]))
def implication(profile,terms):
    """All possibilities for one triple, given a previously certified compatible profile.

    At a root, Aho components cannot be split but several may be merged.
    Restrict to the components containing the query and repeat. A fan in
    any restriction also permits each binary resolution by refinement.
    """
    ensure(len(terms)==len(set(terms))==3 and set(terms)<=profile.leaves,"expected three distinct units")
    domain=profile.leaves
    path=[]
    while True:
        pieces=profile.parts(domain)
        selected=[part for part in pieces if any(x in part for x in terms)]
        path.append(dict(size=len(domain),components=len(pieces),
                         selected=[dict(tips=len(p),query="".join(k for k,x in zip("abc",terms) if x in p))
                                   for p in selected]))
        if len(selected)==3:
            return dict(required=None,possible=["ab|c","ac|b","bc|a","fan"],path=path)
        reduced=frozenset.union(*selected)
        if reduced==domain:
            ensure(len(selected)==2,"connected restriction")
            group,= (g["query"] for g in path[-1]["selected"] if len(g["query"])==2)
            pair=group+"|"+next(k for k in "abc" if k not in group)
            return dict(required=pair,possible=[pair],path=path)
        domain=reduced
