"""Exhaustive check for lifting partial rooted groups against a fixed hierarchy.

The program works entirely on small finite sets. It reads no project data and
contains no selected biological example. Bit masks represent labelled sets.
The lower bits are anchors and all remaining labels are additional units.
"""

import argparse
import itertools
import json
from collections import Counter
from functools import cache
from math import prod


def ensure(ok, why):
    if not ok:
        raise ValueError(why)


def nonempty(s):
    value = s
    while value:
        yield value
        value = (value - 1) & s


def bits(s):
    while s:
        yield s & -s
        s ^= s & -s


def triplet(a, b):
    return bool(a & b and a & ~b and b & ~a)


def laminar(seq):
    return not any(triplet(a, b) for a, b in itertools.combinations(seq, 2))


def partitions(s):
    if not s:
        yield ()
        return
    first = s & -s
    for rest in nonempty(s):
        if rest & first:
            for tail in partitions(s ^ rest):
                yield (rest, *tail)


@cache
def trees(s):
    """All non-plane rooted trees without unary internal vertices, root omitted."""
    if s.bit_count() == 1:
        return ((),)
    out = []
    for blocks in partitions(s):
        if len(blocks) == 1:
            continue
        roots = tuple(v for v in blocks if v.bit_count() > 1)
        for children in itertools.product(*(trees(v) for v in blocks)):
            out.append(tuple(sorted(roots + sum(children, ()))))
    ensure(len(set(out)) == len(out), "duplicated hierarchy")
    return tuple(out)


def adjacency(u, t):
    vertices = (u, *t, *bits(u))
    children = {v: [] for v in vertices}
    for x in vertices[1:]:
        parent = min((v for v in vertices if v != x and x & v == x), key=int.bit_count)
        children[parent].append(x)
    ensure(all(len(children[v]) >= 2 for v in (u, *t)), "invalid contraction")
    return children


def counts(u, f, t, children, a):
    """Predict every lift by the first exterior-anchor level formula."""
    # Ancestors of the MRCA, bottom to top.
    ancestors = sorted((v for v in (*t, u) if a & v == a), key=int.bit_count)
    top = next(i for i, v in enumerate(ancestors) if v & (f ^ a))
    path = ancestors[: top + 1]
    core = sum(v for v in children[path[0]] if v & a)
    if core & (f ^ a):
        return (), 0, 0, 0, 0
    minimum = core
    ways = 1
    family = [core]
    for v in path:
        blocks = [c for c in children[v] if not c & f]
        ways += (1 << len(blocks)) - 1
        for idx in nonempty((1 << len(blocks)) - 1):
            bundle = sum(blocks[k] for k in range(len(blocks)) if idx >> k & 1)
            family.append(core | bundle)
        core |= sum(blocks)
    ensure(len(family) == ways, "single-group formula")
    maximum = core
    e = sum(not c & f for c in children[path[-1]])
    return tuple(sorted(family)), minimum, maximum, path[-1], e


def joint_count(u, f, t, h, routes):
    """Number of indexed lifts, not number of distinct completed trees."""
    graph = adjacency(u, t)
    ending = Counter(routes[a][3] for a in h)

    def descend(v):
        # all states, and states containing the complete subtree for its
        # exact projected target (the two agree when no such target exists).
        children = [c for c in graph[v] if c & f]
        if not children:
            return 1, 1
        e = len(graph[v]) - len(children)
        full = (v & f) in h
        if len(children) == 1:
            ways, complete = descend(children[0])
            return (
                (ways + ((1 << e) - 1) * complete, complete) if full else (ways, ways)
            )
        polynomial = [1]
        for c in children:
            ways, complete = descend(c)
            if (c & f) not in h:
                ensure(ways == complete, "inactive child")
            if ways == complete:
                polynomial = [coef * ways for coef in polynomial]
                continue
            # An active child target can expand to pure siblings only if
            # it already contains the entire anchored child subtree.
            nxt = [0] * (len(polynomial) + 1)
            for i, coef in enumerate(polynomial):
                nxt[i] += coef * complete
                nxt[i + 1] += coef * (ways - complete)
            polynomial = nxt

        def evaluate(colors):
            return sum(coef * (colors - j) ** e for j, coef in enumerate(polynomial))

        labels = ending[v] + 1
        return evaluate(labels + int(full)), evaluate(labels)

    return descend(u)[0]


def audit(n, m):
    u = (1 << n) - 1
    f = (1 << m) - 1
    extra = (0, *nonempty(u ^ f))
    groups = tuple(a for a in nonempty(f) if a != f and a.bit_count() > 1)
    topologies = trees(u)
    anchor_trees = trees(f)
    results = Counter()
    results["trees"] = len(topologies)
    results["anchor_trees"] = len(anchor_trees)

    @cache
    def profiles(t):
        graph = adjacency(u, t)
        table = {}
        for a in groups:
            val = counts(u, f, t, graph, a)
            predicted, lo, hi, _, _ = val
            observed = tuple(
                sorted(a | e for e in extra if not any(triplet(a | e, x) for x in t))
            )
            ensure(predicted == observed, ("lift set", n, m, t, a, predicted, observed))
            if observed:
                common = u
                possible = 0
                for s in observed:
                    common &= s
                    possible |= s
                ensure(
                    (common, possible) == (lo, hi)
                    and lo in observed
                    and hi in observed,
                    ("attainable bounds", t, a),
                )
                sizes = {s.bit_count() for s in observed}
                results["noncontiguous_sizes"] += int(
                    len(sizes) < max(sizes) - min(sizes) + 1
                )
                results["multiple_old_edges"] += int(sum((x & f) == a for x in t) > 1)
            else:
                results["isolated_impossible"] += 1
            ensure(
                bool(predicted) == (not any(triplet(a, v & f) for v in t)),
                "projected crossing",
            )
            results["isolated_groups"] += 1
            table[a] = val
        return table

    @cache
    def joint(t, h):
        table = profiles(t)
        families = [table[a][0] for a in h]
        valid = [s for s in itertools.product(*families) if laminar(s)]
        ensure(bool(valid), ("contraction insufficient", t, h))
        ensure(joint_count(u, f, t, h, table) == len(valid), ("joint recurrence", t, h))
        minima = tuple(table[a][1] for a in h)
        maxima = tuple(table[a][2] for a in h)
        ensure(minima in valid, ("simultaneous minima", t, h))
        obstruction = any(
            not a & b and table[a][3] == table[b][3] and table[a][4]
            for a, b in itertools.combinations(h, 2)
        )
        ensure((maxima not in valid) == obstruction, ("simultaneous maxima", t, h))
        for j in range(len(h)):
            ensure(
                {s[j] for s in valid} == set(families[j]),
                ("nonextendable individual choice", t, h),
            )
        # The empty assignment and all single choices were checked above.
        # A full assignment is checked by direct laminarity at construction.
        for k in range(2, len(h)):
            for selected in itertools.combinations(range(len(h)), k):
                projected = {tuple(s[i] for i in selected) for s in valid}
                candidates = itertools.product(*(families[i] for i in selected))
                allowed = {p for p in candidates if laminar(p)}
                ensure(projected == allowed, ("partial assignments", t, h, selected))
        results["joint_cases_after_contraction"] += 1
        results["maxima_incompatible"] += int(maxima not in valid)
        results["product_overcounts"] += int(len(valid) < prod(map(len, families)))
        results["attainable_joint_assignments"] += len(valid)
        results["minimum_maximum_conflicts_nested"] += int(
            any(
                a & b == a and a != b and triplet(table[a][2], table[b][1])
                for a in h
                for b in h
            )
        )
        return len(valid)

    for t in topologies:
        table = profiles(t)
        conflicts = {a: frozenset(v for v in t if triplet(v & f, a)) for a in groups}
        for h in anchor_trees:
            forbidden = frozenset().union(*(conflicts[a] for a in h))
            reduced = tuple(v for v in t if v not in forbidden)
            ensure(
                bool(forbidden) == any(not table[a][0] for a in h),
                "necessary contraction",
            )
            results["pairs"] += 1
            results["initially_compatible"] += int(not forbidden)
            joint(reduced, h)
    profiles.cache_clear()
    joint.cache_clear()
    return dict(results)


def main(max_n):
    ensure(
        4 <= max_n <= 6, "bound intended for exhaustive labelled tests up to six tips"
    )
    total = Counter()
    for n in range(4, max_n + 1):
        for m in range(3, n):
            evidence = audit(n, m)
            print(n, m, json.dumps(evidence, sort_keys=True), flush=True)
            total.update(evidence)
    print("total", json.dumps(total, sort_keys=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--max-tips", type=int, default=6)
    main(p.parse_args().max_tips)
