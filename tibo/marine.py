"""State-transition spectra for four life forms on a compatible rooted profile.

For each binary topology, retain its own conditional optimum at *all* parent
states. Never prune a tree just because another tree costs less. The vector
stores the three immediate precursor counts and exits, jointly.
"""
from functools import lru_cache
from itertools import product,combinations
from fractions import Fraction
from .systematics.tree import Index
from .joint import _bipartitions,classes
from .validate import require

FORMS=("Terrestrial","Emergent","Submersed","Marine")
ZERO=(0,0,0,0)
EMPTY=(0,(ZERO,))
UNTYPED=(EMPTY,)*4


def costs(ordered):
    return tuple(tuple(abs(i-j) if ordered else int(i!=j) for j in range(4)) for i in range(4))


def counts(i,j):
    return tuple(int(i==k and j==3) for k in range(3))+(int(i==3 and j!=3),)


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


@lru_cache(maxsize=32768)
def combine(a,b):
    """Convolution at a binary fork before charging the edge to its parent."""
    if a==UNTYPED:
        return b
    if b==UNTYPED:
        return a
    return tuple((l+r,tuple(sorted({plus(x,y) for x in left for y in right})))
                 for (l,left),(r,right) in zip(a,b,strict=True))


@lru_cache(maxsize=32768)
def extend(target,metric):
    """All ties for each fixed parent state, with the induced endpoint change."""
    answer=[]
    for i,row in enumerate(metric):
        options=[(cost+c,j,paths) for j,(c,(cost,paths)) in enumerate(zip(row,target,strict=True))]
        minimum=min(x for x,_,_ in options)
        vectors={plus(counts(i,j),p) for x,j,paths in options if x==minimum for p in paths}
        answer.append((minimum,tuple(sorted(vectors))))
    return tuple(answer)


class Histories:
    """Reuse feasible Aho partitions under many alternative observation masks."""
    def __init__(self,profile,limit=2000000):
        self.profile=profile
        self.leaves=profile.leaves
        witness=Index(profile.build())
        profile.verify(witness)
        self.limit=limit
        self.visited=0
        self.splits={}
        self.decomposed={}
        self.reductions=0

    def parts(self,items):
        if items not in self.decomposed:
            self.decomposed[items]=tuple(self.profile.parts(items))
        return self.decomposed[items]

    def partitions(self,items):
        if items not in self.splits:
            components=self.parts(items)
            n=(1<<(len(components)-1))-1
            self.visited+=n
            require(0<n and self.visited<=self.limit,"too many partitions for an exact four-state profile")
            self.splits[items]=tuple(_bipartitions(components))
        return self.splits[items]

    def solve(self,observed,ordered=False):
        require(len(self.leaves)>=2 and observed.keys()<=self.leaves and
                all(type(v) is int and 0<=v<4 for v in observed.values()),"invalid life form")
        metric=costs(ordered)
        coded=set(observed)
        marine={x for x,v in observed.items() if v==3}
        memo={}
        def dp(items):
            if items in memo:
                return memo[items]
            if items.isdisjoint(coded):
                # Global feasibility was certified first. All positive off-diagonal
                # costs force the parent state throughout an unobserved subtree.
                result={UNTYPED}
            elif len(items)==1:
                state=observed[next(iter(items))]
                result={tuple((row[state],(counts(i,state),)) for i,row in enumerate(metric))}
            else:
                # Within a proper subtree with no observed Marine state, an
                # unobserved-only Aho component can be reattached outside all
                # observed components. This changes only unary lengths between
                # informative forks. In either metric such paths cannot add an
                # entry to Marine in an optimum; an exit, if required, occurs
                # once. Never shorten paths above an observed Marine tip.
                if items!=self.leaves and items.isdisjoint(marine):
                    active=[p for p in self.parts(items) if not p.isdisjoint(coded)]
                    reduced=frozenset.union(*active)
                    if reduced!=items:
                        self.reductions+=1
                        memo[items]=dp(reduced)
                        return memo[items]
                result=set()
                for u,v in self.partitions(items):
                    for a,b in product(dp(u),dp(v)):
                        joint=combine(a,b)
                        result.add(joint if items==self.leaves else extend(joint,metric))
            require(result,"no feasible four-state configurations")
            memo[items]=result
            return result
        return frozenset(dp(self.leaves))


def kinds(signatures,root=None):
    require(root is None or (type(root) is int and 0<=root<4),"invalid root state")
    admissible=range(4) if root is None else [root]
    result=set()
    for state_costs in signatures:
        minimum=min(state_costs[s][0] for s in admissible)
        by_state=tuple((s,state_costs[s][1]) for s in admissible if state_costs[s][0]==minimum)
        result.add((minimum,by_state))
    require(result,"no fitted trees")
    return sorted(result)


def binary_regimes(signatures,root=0):
    """Every strictly positive ratio, including an exact tie only at a point."""
    def optima(x):
        # Scale differs across rays. Compare only states and tied pairs.
        return tuple(sorted({(states,pairs) for _,states,pairs in classes(signatures,root,x.numerator,x.denominator)}))
    def breakpoints(signature):
        v=set(p for s in (range(2) if root is None else [root]) for p in signature[s])
        for (g,h),(a,b) in combinations(v,2):
            if g!=a:
                w=Fraction(b-h,g-a)
                if w>0 and all(w*g+h<=w*i+j for i,j in v):
                    yield w
    points=sorted(set(w for f in signatures for w in breakpoints(f)))
    a=Fraction()
    for b in points:
        yield "interval",str(a),str(b),optima((a+b)/2)
        yield "tie",str(b),str(b),optima(b)
        a=b
    yield "interval",str(a),"infinity",optima(a+1)
