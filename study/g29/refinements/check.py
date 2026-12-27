"""Exhaustive control. Generate labeled binary refinements and all state assignments."""

import json
import sys
from collections import Counter
from functools import cache
from itertools import product
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import parsimony as p


def arms(tree):
    return tree if isinstance(tree, tuple) else ()


def fold(children):
    if len(children) == 1:
        yield children[0]
        return
    for subset in range(1 << (len(children) - 1)):
        a = [children[0]]
        b = []
        for i, y in enumerate(children[1:]):
            (a if subset >> i & 1 else b).append(y)
        if b:
            yield from product(fold(tuple(a)), fold(tuple(b)))


def refinements(tree):
    children = arms(tree)
    if not children:
        yield tree
    elif len(children) == 1:
        for u in refinements(children[0]):
            yield (u,)
    else:
        for combination in product(*(refinements(c) for c in children)):
            yield from fold(combination)


def number(tree):
    return prod(range(1, 2 * len(arms(tree)) - 2, 2)) * prod(map(number, arms(tree)))


@cache
def assignments(tree):
    # Enumerate all states, with no filtering on score or optimality.
    cs = arms(tree)
    if not cs:
        return frozenset((s, 0, 0) for s in [0, 1] if tree in (s, "?"))
    all_rows = set()
    for s in (0, 1):
        for rows in product(*(assignments(c) for c in cs)):
            gain = sum(g + (x > s) for x, g, l in rows)
            loss = sum(l + (x < s) for x, g, l in rows)
            all_rows.add((s, gain, loss))
    return frozenset(all_rows)


def optimum(tree, root):
    rows = {(g, l) for s, g, l in assignments(tree) if root is None or root == s}
    if not rows:
        return set()
    k = min(g + l for g, l in rows)
    return {(g, l) for g, l in rows if g + l == k}


def summary(vectors):
    if not vectors:
        return None
    lo = min(g + l for g, l in vectors)
    return lo, {(g, l) for g, l in vectors if g + l == lo}


def verify(tree, stats):
    soft = {root: set() for root in (0, 1, None)}
    n = 0
    for t in refinements(tree):
        n += 1
        for root, union in soft.items():
            union.update(optimum(t, root))
    if n != number(tree):
        raise AssertionError(("refinement count", tree, n))
    stats["trees"] += 1
    stats["refinements"] += n
    for root, vals in soft.items():
        hard = optimum(tree, root)
        a = p.minimum(tree, root)
        b = p.minimum(tree, root, True)
        extrema = p.extrema(tree, root)
        ans = p.per_refinement(tree, root)
        calc = {pair for k, v in ans.items() for pair in p.unpack(k, v)}
        limits = (min(map(sum, vals)), max(map(sum, vals))) if vals else None
        if (
            a != summary(hard)
            or b != summary(vals)
            or limits != extrema
            or calc != vals
        ):
            raise AssertionError(
                (
                    tree,
                    root,
                    summary(hard),
                    a,
                    summary(vals),
                    b,
                    limits,
                    extrema,
                    vals,
                    calc,
                )
            )
        stats["root_checks"] += 1
        stats["infeasible_root"] += not vals
        if vals:
            stats["soft_varies"] += limits[0] != limits[1]
            stats["hard_tied_vectors"] += len(hard) > 1
            stats["joint_tied_vectors"] += len(b[1]) > 1
            if limits[1] > a[0]:
                raise AssertionError(
                    "binary refinement cannot raise optimum above hard score"
                )


@cache
def shapes(n):
    if n == 1:
        return (0,)

    def sequences(left):
        if left == 0:
            yield ()
            return
        for k in range(1, min(left + 1, n)):
            for t in shapes(k):
                for rest in sequences(left - k):
                    yield (t, *rest)

    return tuple(sorted({tuple(sorted(t, key=repr)) for t in sequences(n)}, key=repr))


def colour(tree, states):
    seq = iter(states)

    def convert(t):
        if not arms(t):
            return next(seq)
        return tuple(sorted(map(convert, t), key=repr))

    return convert(tree)


def main():
    totals = {}
    for n in range(1, 7):
        stats = Counter()
        all_t = {
            colour(t, q) for t in shapes(n) for q in product((0, 1, "?"), repeat=n)
        }
        for tree in sorted(all_t, key=repr):
            verify(tree, stats)
        totals[str(n)] = stats
        print(n, stats, file=sys.stderr, flush=True)
        assignments.cache_clear()
    extra = Counter()
    for t in [
        (0,),
        ("?",),
        (1,),
        ((1, 1),),
        ((1,), 1),
        (((0, 1),),),
        ((0, 1, 1),),
        (((1,), ("?",), (1,)), (0, 0, 1)),
    ]:
        verify(t, extra)
    totals["unary"] = extra
    exact = 0
    for n in range(2, 13):
        for a in range(n + 1):
            for b in range(n - a + 1):
                t = (0,) * a + (1,) * b + ("?",) * (n - a - b)
                if p.profile(t, limit=None, use_star=False) != p.profile(t):
                    raise AssertionError(("star", t))
                exact += 1
    totals["star_profile_checks"] = exact
    wide = {}
    for t in [
        (0,) * 1000 + (1,) * 1000 + ("?",) * 1000,
        (1,) * 3000,
        ("?",) * 3000,
        ((0, 1),) * 1200,
    ]:
        for r in (None, 0):
            h = p.minimum(t, r, False)
            m = p.minimum(t, r, True)
            ext = p.extrema(t, r)
            try:
                all_scores = p.per_refinement(t, r)
                num = sum(mask.bit_count() for mask in all_scores.values())
            except p.RefinementLimit:
                num = None
            tag = str(len(wide) + 1)
            wide[tag] = {
                "degree": len(t),
                "child_counts": {str(k): v for k, v in Counter(t).items()},
                "root": r,
                "hard": h[0],
                "hard_ties": len(h[1]),
                "joint": m[0],
                "joint_ties": len(m[1]),
                "limits": ext,
                "per_tree_vectors": num,
            }
    totals["wide"] = wide
    print(json.dumps(totals, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
