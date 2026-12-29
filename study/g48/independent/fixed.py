"""Independent weighted enumeration of fixed trees and exact support in the cost ratio."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod

from study.g45.independent.gray import EMPTY, ROOTS, combine, edge, leaf, require


def buckets(space, labels):
    """Partition the unrestricted owners once, including all genuine placements."""
    require(
        labels.keys() <= space.check() and all(x in (0, 1) for x in labels.values()),
        "unexpected terminal observations",
    )
    possible = defaultdict(set)
    required = Counter()
    fixed = {k: EMPTY for k in space.parent}
    depth = {}
    ancestors = {}
    for k, p in space.parent.items():
        depth[k] = depth.get(p, -1) + 1
        ancestors[k] = ancestors.get(p, set()) | {k}
    for u, k in space.anchors.items():
        if u in labels:
            possible[k].add(labels[u])
            required[k] += 1
            fixed[k] = combine(fixed[k], leaf(labels[u]))
    packets = {}
    for b, units in space.blocks.items():
        values = [labels[u] for u in units if u in labels]
        packet = EMPTY
        for v in values:
            packet = combine(packet, leaf(v))
        packets[b] = packet
        for k in space.options[b]:
            possible[k].update(values)
        shared = set.intersection(*(ancestors[k] for k in space.options[b]))
        common = max(shared, key=depth.get)
        required[common] += len(values)
    for k in reversed(space.parent):
        p = space.parent[k]
        if p:
            required[p] += required[k]
            possible[p].update(possible[k])
    require(required[space.root] == len(labels), "missing measured leaves")
    # For any nonempty homogeneous subtree, its external message is fixed:
    # zero if the parent agrees, otherwise a single boundary change.
    same = {}
    for k, p in space.parent.items():
        if not p:
            continue
        if p in same:
            same[k] = same[p]
        elif len(possible[k]) == 1:
            same[k] = None if required[k] else k
    groups = {}
    for b, locations in space.options.items():
        groups[b] = defaultdict(list)
        for k in locations:
            code = None if packets[b] == EMPTY else same.get(k, k)
            groups[b][code].append(k)
        groups[b] = tuple(tuple(v) for v in groups[b].values())
    return fixed, packets, groups


def evaluate(space, fixed, packets, owners):
    """Score the given placement on the original multifurcations."""
    state = fixed.copy()
    for b, k in owners.items():
        state[k] = combine(state[k], packets[b])
    for k in reversed(space.parent):
        p = space.parent[k]
        if p:
            state[p] = combine(state[p], edge(state[k]))
    return state[space.root]


def enumerate_trees(space, labels, pivot, domains):
    """Compute each full-domain class once. Count each subset by intersection."""
    fixed, packets, groups = buckets(space, labels)
    arrangements = prod(map(len, space.options.values()))
    out = {k: Counter() for k in domains}
    examples = {}
    for chosen in product(*groups.values()):
        selections = dict(zip(groups, chosen, strict=True))
        owners = {b: v[0] for b, v in selections.items()}
        score = evaluate(space, fixed, packets, owners)
        axis = selections[pivot] if pivot else ("*",)
        weight = prod(map(len, chosen)) // len(axis)
        for name, values in domains.items():
            matches = [k for k in axis if k in values]
            if not matches:
                continue
            out[name][score] += weight * len(matches)
            if (name, score) not in examples:
                sample = owners | ({pivot: matches[0]} if pivot else {})
                require(
                    evaluate(space, fixed, packets, sample) == score, "invalid class representative"
                )
                examples[name, score] = sample
    axis = len(space.options[pivot]) if pivot else 1
    for k, v in domains.items():
        require(out[k].total() * axis == arrangements * len(v), "weight loss")
    require(
        out.get("maximal_union", Counter()) + out.get("gap", Counter()) == out["deferred"],
        "unexpected gap or duplicate count",
    )
    return out, examples, prod(map(len, groups.values()))


@cache
def ranges(profile, root):
    """Solve the linear inequalities for each vector against all competitors.

    A point optimum may have equal positive lower and upper limits. Zero and
    infinity are never included. The upper sentinel None means no upper bound.
    """
    triples = [(r, g, l) for r in ROOTS[root] for g, l in profile[r]]
    result = []
    for r, g, l in triples:
        lo = Fraction(0)
        hi = None
        for _, a, b in triples:
            if g == a:
                if l > b:
                    break
                continue
            cut = Fraction(b - l, g - a)
            if g < a:
                lo = max(lo, cut)
            elif hi is None or cut < hi:
                hi = cut
        else:
            if hi is None or (hi > 0 and lo <= hi):
                result.append(((r, g, l), lo, hi))
    require(bool(result), "uncovered positive ratios")
    return tuple(sorted(result))


def at(profile, root, ratio):
    require(ratio > 0, "nonpositive ratio")
    return tuple(
        t for t, lo, hi in ranges(profile, root) if lo <= ratio and (hi is None or ratio <= hi)
    )


def one_gain(profile, root):
    limits = {(lo, hi) for (_, g, _), lo, hi in ranges(profile, root) if g == 1}
    require(len(limits) <= 1, "different losses cannot both be optimal at fixed gains")
    return next(iter(limits), None)


def thresholds(histogram, root):
    intervals = [one_gain(p, root) for p in histogram]
    live = [v for v in intervals if v is not None]
    if not live:
        return "", ""
    possible = min(a for a, _ in live)
    simultaneous = max(a for a, _ in live)
    common = len(intervals) == len(live) and all(b is None or simultaneous <= b for _, b in live)
    return (
        str(possible) if possible else "0+",
        (str(simultaneous) if simultaneous else "0+") if common else "",
    )


def describe(profile):
    return tuple("|".join(f"{g},{l}" for g, l in series) for series in profile)
