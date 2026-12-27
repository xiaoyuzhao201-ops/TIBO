"""Binary trait changes on ALL admissible binary trees for a rooted profile.

A signature stores both root-state frontiers for the SAME tree. With strictly
positive transition costs a dominated gain/loss pair cannot be optimal. No
assumption of uniform topology frequencies is needed. These are possibility
sets; no posterior masses or counts of assignments are inferred.
"""
from functools import lru_cache
from itertools import product

from .systematics.common import Profile
from .systematics.tree import Index
from .validate import require


def _front(pairs):
    result = []
    for a,b in sorted(pairs):
        if not result or b < result[-1][1]:
            result.append((a,b))
    return tuple(result)


@lru_cache(maxsize=8192)
def _merge(left, right):
    return tuple(_front((a+c,b+d) for a,b in left[state] for c,d in right[state])
                 for state in (0,1))


@lru_cache(maxsize=8192)
def _edge(at_root):
    return (_front((*at_root[0], *((a+1,b) for a,b in at_root[1]))),
            _front((*at_root[1], *((a,b+1) for a,b in at_root[0]))))


def _bipartitions(components):
    """Orient an unordered partition by fixing its first component on the left."""
    n = len(components)
    for bits in range((1 << (n-1))-1):
        a,b = set(components[0]),set()
        for i,block in enumerate(components[1:]):
            (a if bits & (1 << i) else b).update(block)
        yield frozenset(a), frozenset(b)


def frontiers(profile, observed, *, limit=200000):
    """Distinct Pareto signatures over all binary displaying trees.

    Uncoloured leaves are free, not zeros. A homogeneous proper subtree has
    a single optimal signature when viewed from its parent, independent of
    its possible resolutions. Root summaries omit the fictitious stem.
    """
    require(len(profile.leaves) >= 2 and set(observed) <= profile.leaves and
            all(type(v) is int and v in (0,1) for v in observed.values()), "invalid profile observations")
    # Prove global feasibility first. Every induced subproblem can then
    # display at least the restriction of this witness, including any
    # homogeneous subproblem skipped by the optimization below.
    witness = Index(profile.build())
    profile.verify(witness)
    zero, one = ({u for u,v in observed.items() if v==s} for s in (0,1))
    cache = {}
    budget = limit

    def solve(items):
        nonlocal budget
        if items in cache:
            return cache[items]
        root = items==profile.leaves
        if not root and (items.isdisjoint(zero) or items.isdisjoint(one)):
            # Parent 0, parent 1. If there are no observed states,
            # either constant assignment costs nothing.
            return frozenset([(((int(not items.isdisjoint(one)),0),),
                               ((0,int(not items.isdisjoint(zero))),))])
        components = profile.parts(items)
        budget -= (1 << (len(components)-1))-1
        require(budget >= 0, "joint binary split budget exceeded; no partial answer")
        signatures = set()
        for a,b in _bipartitions(components):
            for left,right in product(solve(a),solve(b)):
                f = _merge(left,right)
                signatures.add(f if root else _edge(f))
        require(signatures, "empty admissible tree family")
        cache[items] = frozenset(signatures)
        return cache[items]

    return solve(profile.leaves)


def classes(signatures, root=0, gain=1, loss=1):
    """Possible (minimum cost, optimal root states, optimal pairs) by topology."""
    require((root is None or (type(root) is int and root in (0,1))) and
            all(type(x) is int and x>0 for x in (gain,loss)), "invalid joint model")
    kinds = set()
    for f in signatures:
        entries = [(a*gain+b*loss,state,(a,b)) for state in ((0,1) if root is None else (root,))
                   for a,b in f[state]]
        score = min(v[0] for v in entries)
        best = [r for r in entries if r[0]==score]
        kinds.add((score,tuple(sorted({r[1] for r in best})),tuple(sorted({r[2] for r in best}))))
    require(kinds,"no attainable signature")
    return sorted(kinds)
