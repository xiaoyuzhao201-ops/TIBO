"""Exhaustive finite check for universal clades of independent edge placements.

Only synthetic, rooted, unordered trees. No project data or application imports.
Each leaf is a power of two. A clade is a leaf mask; a collection of clades
is itself a bitset indexed by those masks.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import prod
import os


def check(ok, info):
    if not ok:
        raise AssertionError(info)


def insert(tree, leaf):
    """Inverse of deleting the last leaf and suppressing a unary parent."""
    yield tree, leaf  # new parent, including above the current root
    if isinstance(tree, tuple):
        yield (*tree, leaf)  # new daughter on an existing fork
        for i, child in enumerate(tree):
            for new in insert(child, leaf):
                yield tree[:i] + (new,) + tree[i+1:]


@lru_cache(None)
def trees(n):
    if n == 1:
        return (1,)
    return tuple(t for prev in trees(n-1) for t in insert(prev, 1 << (n-1)))


def restricted(tree, keep):
    """Return its leaf mask and set of clusters after restriction."""
    if isinstance(tree, int):
        return (tree, 1 << tree) if tree & keep else (0, 0)
    leaves = family = 0
    for child in tree:
        mask, clades = restricted(child, keep)
        leaves |= mask
        family |= clades
    return leaves, family | (1 << leaves) if leaves else 0


def members(bits):
    while bits:
        smallest = bits & -bits
        yield smallest.bit_length()-1
        bits ^= smallest


def location(tree, anchors, leaf):
    """Recover one graft from the full tree, irrespective of other grafts.

    The smallest restricted cluster containing this leaf and any anchor must
    have exactly two children: the graft and its sister anchor cluster.
    """
    _, family = restricted(tree, anchors | leaf)
    smallest = next(m for m in members(family) if m & leaf and m & anchors)
    sister = smallest ^ leaf
    if family & (1 << sister):
        return sister
    return None  # directly at a branching vertex, not in an edge interior


def catalogue(n, k):
    """Group *all* admissible full trees by their induced anchor and edge choices."""
    anchor = (1 << n)-1
    universe = (1 << (n+k))-1
    grafts = tuple(1 << (n+i) for i in range(k))
    buckets = defaultdict(dict)
    counts = Counter()
    seen = set()
    for tree in trees(n+k):
        _, full = restricted(tree, universe)
        check(full not in seen, ("repeated unordered tree", tree))
        seen.add(full)
        places = tuple(location(tree, anchor, x) for x in grafts)
        if None in places:
            continue
        _, base = restricted(tree, anchor)
        table = buckets[base]
        table[places] = table.get(places, full) & full
        counts[base, places] += 1
    check(len(buckets) == len(trees(n)), "omitted anchor tree")
    for base, table in buckets.items():
        edges = tuple(members(base))
        check(len(table) == len(edges)**k, "missing edge assignment")
        for assignment in table:
            # Independent second check: an edge with m grafts has exactly
            # as many resolutions as a tree on the m labels and one continuing tip.
            expected = prod(len(trees(m+1)) for m in Counter(assignment).values())
            check(counts[base, assignment] == expected, ("edge multiplicity", assignment))
    return buckets, sum(counts.values())


def cuts(edges):
    """For each vertex, return the masks of edges strictly and weakly below it."""
    for cluster in edges:
        below = sum(1 << x for x in edges if x & cluster == x)
        yield cluster, below ^ (1 << cluster), below


def predicted(boundaries, choices, extra_singletons):
    family = extra_singletons
    for cluster, strict, inclusive in boundaries:
        for region in (strict, inclusive):
            mask = cluster
            for leaf, options in choices:
                inside = options & region
                if inside and inside != options:
                    break
                if inside:
                    mask |= leaf
            else:
                family |= 1 << mask
    return family


def audit(n, k):
    buckets, admissible = catalogue(n, k)
    grafts = tuple(1 << (n+i) for i in range(k))
    singles = sum(1 << x for x in grafts)
    tested = 0
    for base, table in buckets.items():
        edges = tuple(members(base))
        boundaries = tuple(cuts(edges))
        options = []
        for bits in range(1, 1 << len(edges)):
            offered = tuple(edges[i] for i in members(bits))
            options.append((sum(1 << e for e in offered), offered))
        for proposal in product(options, repeat=k):
            # Intersection across all full trees via the disjoint assignment buckets.
            actual = -1
            for assignment in product(*(p[1] for p in proposal)):
                actual &= table[assignment]
            choices = tuple((s, p[0]) for s, p in zip(grafts, proposal))
            result = predicted(boundaries, choices, singles)
            check(actual == result, (n, k, edges, choices, tuple(members(result ^ actual))))
            tested += 1
    return len(trees(n+k)), admissible, tested


def exceptions():
    # ((a,b),c), with incoming edges indexed by descendant masks.
    a,b,c,x,y = 1,2,4,8,16
    ab = a | b
    base = sum(1 << m for m in (a,b,c,ab,ab|c))
    table = catalogue(3, 2)[0][base]
    target = 1 << (ab | x)
    # Correlation prevents simultaneous placement on ab, preserving ab+x.
    linked = table[ab,c] & table[a,ab]
    check(linked & target and not (linked & table[ab,ab] & target), "independence example")
    # Allowing grafts at vertices eliminates a clade that the edge rule predicts.
    _, direct = restricted(((a,b,x),c), a|b|c|x)
    check(not direct & (1 << (a|x)), "endpoint example")
    # Fixed order on one edge forces an intermediate anchored clade.
    _, ordered = restricted(((((a,b),x),y),c), a|b|c|x|y)
    check(ordered & target and not table[ab,ab] & target, "order example")


def main():
    if hasattr(os, "nice") and os.nice(0) < 18:
        os.nice(18-os.nice(0))
    check(tuple(len(trees(i)) for i in range(1,7)) == (1,1,4,26,236,2752), "tree census")
    exceptions()
    print("anchors grafts full_trees admissible profiles")
    total = Counter()
    for n in range(1, 5):
        for k in range(min(3,6-n)+1):
            full, admissible, tested = audit(n, k)
            print(n, k, full, admissible, tested)
            total.update(profiles=tested, cases=1, admissible=admissible)
    print("OK", dict(total))


if __name__ == "__main__":
    main()
