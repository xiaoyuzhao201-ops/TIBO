"""Projection and overlap of exact Cartesian products of labeled block positions."""

from collections import Counter, defaultdict
from math import prod

from .systematics import ensure


def amount(domain):
    return prod(map(len, domain.values()))


def overlap(domains):
    """The per-block intersection. Inputs must have identical labeled blocks."""
    first = domains[0]
    ensure(all(d.keys() == first.keys() for d in domains), "cannot compare different leaf sets")
    return {k: frozenset.intersection(*(d[k] for d in domains)) for k in first}


def differences(left, right):
    shared = amount(overlap((left, right)))
    return amount(left) - shared, shared, amount(right) - shared


def support(boxes):
    """Count projected positions once by the exact subset of products admitting them.

    Each block choice restricts a bit mask of the products which still admit
    the partial assignment. This counts the union without assuming disjointness
    or containment and without enumerating complete assignments.
    """
    fields = sorted(boxes[0])
    ensure(all(d.keys() == boxes[0].keys() for d in boxes), "different projection scope")
    state = Counter({(1 << len(boxes)) - 1: 1})
    for b in fields:
        admitted = defaultdict(int)
        for j, options in enumerate(boxes):
            for k in options[b]:
                admitted[k] |= 1 << j
        choices = Counter(admitted.values())
        after = Counter()
        for a, n in state.items():
            for subset, m in choices.items():
                if a & subset:
                    after[a & subset] += n * m
        state = after
    for j, d in enumerate(boxes):
        ensure(
            sum(n for subset, n in state.items() if subset & (1 << j)) == amount(d),
            "lost a projected placement",
        )
    return state


def projected_classes(cases):
    """Deduplicate identical projections while retaining every exact root and every extension."""
    classes = {}
    lookup = defaultdict(list)
    for panel, items in cases.items():
        for key, placement in items.items():
            projected = placement.projected
            canonical = tuple(sorted(projected.items()))
            slot = classes.setdefault(canonical, len(classes))
            lookup[panel].append((key, slot, placement.extensions))
    counts = support([dict(v) for v in classes])
    return counts, lookup


def frequencies(counts, lookup, panels):
    """Placements per distinct root and per full-to-projected fiber for each panel."""
    summary = Counter()
    membership = Counter()
    for mask, number in counts.items():
        found = []
        for panel in panels:
            roots = [copies for _, j, copies in lookup[panel] if mask & (1 << j)]
            if roots:
                found.append(panel)
                summary[panel, len(roots), sum(roots)] += number
        ensure(found, "projected point with no admissible treatment")
        membership[tuple(found)] += number
    return summary, membership
