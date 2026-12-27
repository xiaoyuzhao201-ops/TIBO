"""Least masking for compatibility of rooted trees on a shared label set.

A crossing A,B survives exactly when all three cells survive. An admissible
mask therefore contains *all* members of at least one cell per crossing.
The original trees and their label maps are never edited.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from math import prod
from . import ensure
from .common import Union
from .compare import Crossings,signature


def crossings(left,right):
    def key(group):
        return "tbc"+signature(group)
    index=Crossings(right)
    for a in left:
        for b in index.conflicts(a):
            yield (key(a),key(b)),(a&b,a-b,b-a)


def least(cells):
    """All distinct minimum masks within one component. No multiplicity for branch order."""
    items=tuple(sorted({u for row in cells for slot in row for u in slot}))
    positions={u:1<<i for i,u in enumerate(items)}
    clauses={tuple(sorted(sum(positions[u] for u in slot) for slot in row)) for row in cells}
    ensure(all(len(c)==3 and min(c)>0 and all(a&b==0 for a,b in combinations(c,2)) for c in clauses),
           "invalid crossing cells")
    clauses=tuple(sorted(clauses))

    def minimal(choices):
        table=sorted(set(choices),key=lambda x:(x.bit_count(),x))
        out=[]
        for v in table:
            if all(a&v!=a for a in out):
                out.append(v)
        return tuple(out)

    @lru_cache(maxsize=None)
    def solve(rows):
        if not rows:
            return frozenset({0})
        # A clause with large disjoint cells is likely to give an early cost bound.
        pivot=max(rows,key=lambda r:(min(x.bit_count() for x in r),-len(r),sum(x.bit_count() for x in r)))
        answer=set()
        best=len(items)+1
        for v in sorted(pivot,key=lambda k:(k.bit_count(),k)):
            if v.bit_count()>best:
                break
            residual=set()
            bound=v.bit_count()
            for req in rows:
                left=[x&~v for x in req]
                if not all(left):
                    continue
                simplified=minimal(left)
                residual.add(simplified)
                bound=max(bound,v.bit_count()+min(x.bit_count() for x in simplified))
            if bound>best:
                continue
            for suffix in solve(tuple(sorted(residual))):
                mask=v|suffix
                n=mask.bit_count()
                if n<best:
                    answer.clear()
                    best=n
                if n==best:
                    answer.add(mask)
        ensure(answer,"empty solution family")
        return frozenset(answer)

    answer=solve(clauses)
    return sorted(tuple(k for i,k in enumerate(items) if x>>i&1) for x in answer)


def audit(a,b):
    common=a.leaf.keys()&b.leaf.keys()
    keys={x:x for x in common}
    left=a.projected_splits(keys)
    right=b.projected_splits(keys)
    tests=list(crossings(left,right))
    by=defaultdict(list)
    # Disjoint label supports give independent choices; chain nesting alone does not.
    u=Union(range(len(tests)))
    for j,(_,slots) in enumerate(tests):
        for slot in slots:
            for x in slot:
                if by[x]:
                    u.join(j,by[x][0])
                by[x].append(j)
    links=[]
    variants=[]
    members=[]
    components=[]
    for component,group in enumerate(u.components(),1):
        blocks=[tests[j] for j in sorted(group)]
        units=frozenset(x for _,slots in blocks for cell in slots for x in cell)
        solutions=least([slots for _,slots in blocks])
        n=len(solutions[0])
        for (g,h),(xy,x,y) in blocks:
            links.append(dict(component=component,first=g,second=h,both=",".join(sorted(xy)),
                              first_only=",".join(sorted(x)),second_only=",".join(sorted(y))))
        for j,excluded in enumerate(solutions,1):
            mask=set(excluded)
            ensure(len(mask)==n and all(any(slot<=mask for slot in slots) for _,slots in blocks),
                   "mask fails to cover a crossing")
            variants.append(dict(component=component,choice=j,minimum=n,masked=",".join(excluded)))
        counts=Counter(x for s in solutions for x in s)
        for x in sorted(counts):
            members.append(dict(component=component,record=x,choices=len(solutions),frequency=counts[x],
                                required=int(counts[x]==len(solutions))))
        components.append(dict(component=component,units=len(units),crossings=len(blocks),
                          first=len({part[0] for part,_ in blocks}),second=len({part[1] for part,_ in blocks}),
                          minimum=n,choices=len(solutions),essential=sum(v==len(solutions) for v in counts.values())))
    report=dict(common=len(common),first=len({g for (g,h),_ in tests}),second=len({h for (g,h),_ in tests}),
                crossings=len(tests),components=len(components),minimum=sum(r["minimum"] for r in components),
                alternatives=prod(r["choices"] for r in components),essential=sum(r["essential"] for r in components),
                eligible=len(members))
    return report,components,links,variants,members
