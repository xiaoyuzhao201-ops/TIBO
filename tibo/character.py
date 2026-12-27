"""Exact parsimony on observed plant trees. Costs are integers or rational ratios.

A leaf is a known integer state or None. Internal nodes are non-empty tuples.
No free stem above the root is added. A unary tuple means an observed path,
not a missing leaf. The per-refinement score recurrence is independent of the
gain/loss grammar used by study/g29/refinements.
"""

from fractions import Fraction
from functools import lru_cache

from .systematics import ensure

ZERO = ((0, 0),)
FORMS = ("Terrestrial", "Emergent", "Submersed", "Marine")
ROOTS = ("0", "1", "free")
RATES = {"1:1": (1, 1), "2:1": (2, 1), "1:2": (1, 2)}
ORIGIN = (0, 0, 0, 0)
ZERO4 = (0, (ORIGIN,))
GAP = 10**9


def check_leaf(value, size):
    if value is not None:
        ensure(type(value) is int and 0 <= value < size, "illegal state")


def validate(tree, size):
    """Validate before caching. True and 1 share equality in Python tuples."""
    if isinstance(tree, tuple):
        ensure(tree, "empty fork")
        for c in tree:
            validate(c, size)
    else:
        check_leaf(tree, size)


def pareto(items):
    """Increasing first coordinate, strictly decreasing second coordinate."""
    frontier = []
    for u, v in sorted(set(items)):
        if not frontier or v < frontier[-1][1]:
            frontier.append((u, v))
    return tuple(frontier)


@lru_cache(maxsize=16384)
def sum2(a, b):
    if a == ZERO:
        return b
    if b == ZERO:
        return a
    return pareto((i + k, j + l) for i, j in a for k, l in b)


def offset(front, parent, n):
    return tuple((i + (n if not parent else 0), j + (n if parent else 0)) for i, j in front)


@lru_cache(maxsize=16384)
def arms(child, parent):
    return pareto((*child[parent], *offset(child[1 - parent], parent, 1)))


@lru_cache(maxsize=8192)
def fold2(children, soft):
    """Conditional Pareto frontiers at the true root of this subtree.

    If the top fork can be freely refined, fix the state at each immediate
    child root. Mixed colours need just one change, obtained by grouping
    all opposite children. If every child is opposite, both daughter clades
    require a change. Extra backtracking cannot dominate these witnesses.
    """
    ensure(children, "empty fork")
    if not soft or len(children) <= 2:
        out = [ZERO, ZERO]
        for child in children:
            for p in (0, 1):
                out[p] = sum2(out[p], arms(child, p))
        return tuple(out)
    mono0, mono1 = children[0]
    mixed = ()
    for child in children[1:]:
        x, y = child
        mixed = pareto((*sum2(mono0, y), *sum2(mono1, x), *sum2(mixed, pareto((*x, *y)))))
        mono0 = sum2(mono0, x)
        mono1 = sum2(mono1, y)
    return tuple(
        pareto((*same, *offset(mixed, p, 1), *offset(other, p, 2)))
        for p, same, other in ((0, mono0, mono1), (1, mono1, mono0))
    )


def frontiers(tree, soft=False):
    validate(tree, 2)
    return _frontiers(tree, soft)


@lru_cache(maxsize=8192)
def _frontiers(tree, soft=False):
    if not isinstance(tree, tuple):
        check_leaf(tree, 2)
        return tuple(ZERO if tree in (None, i) else () for i in (0, 1))
    return fold2(tuple(_frontiers(c, soft) for c in tree), soft)


def roots(root, size=2):
    if root == "free":
        return range(size)
    ensure(root in tuple(map(str, range(size))), "bad root")
    return (int(root),)


def optimum(front, root="0", cost="1:1"):
    in_cost, out_cost = RATES[cost]
    values = [(in_cost * x + out_cost * y, (r, x, y)) for r in roots(root) for x, y in front[r]]
    ensure(values, "root incompatible with observations")
    score = min(i for i, _ in values)
    return score, tuple(sorted(t for i, t in values if i == score))


def regimes(front, root):
    """Closed intervals of optimality for gain cost r>0 at loss cost 1.

    A singleton interval represents a tied optimum at just one breakpoint.
    0 and infinity are open endpoints. Empty regions are omitted.
    """
    possible = [(r, x, y) for r in roots(root) for x, y in front[r]]
    output = []
    for r, x, y in possible:
        lo = Fraction(0)
        hi = None
        for _, a, b in possible:
            if a == x and y > b:
                break
            if a < x:
                bound = Fraction(b - y, x - a)
                hi = min(bound, hi) if hi is not None else bound
            if a > x:
                lo = max(lo, Fraction(y - b, a - x))
        else:
            if hi is None or hi > 0 and lo <= hi:
                output.append((r, x, y, str(lo), str(hi) if hi is not None else "inf"))
    return tuple(sorted(output))


def vector(r, s):
    return tuple(int(r == k and s == 3) for k in range(3)) + (int(r == 3 and s != 3),)


def plus4(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


@lru_cache(maxsize=8192)
def edge4(child, parent, ordered):
    options = []
    for r, (score, counts) in enumerate(child):
        if not counts:
            continue
        step = abs(parent - r) if ordered else int(parent != r)
        options.append((score + step, vector(parent, r), counts))
    best = min(t[0] for t in options)
    return best, tuple(
        sorted({plus4(x, y) for score, x, counts in options if score == best for y in counts})
    )


@lru_cache(maxsize=8192)
def accumulate4(a, b):
    if a == ZERO4:
        return b
    if b == ZERO4:
        return a
    return a[0] + b[0], tuple(sorted({plus4(x, y) for x in a[1] for y in b[1]}))


def four(tree, ordered=False):
    validate(tree, 4)
    return _four(tree, ordered)


@lru_cache(maxsize=8192)
def _four(tree, ordered=False):
    if not isinstance(tree, tuple):
        check_leaf(tree, 4)
        return tuple(ZERO4 if tree in (None, i) else (GAP, ()) for i in range(4))
    ensure(tree, "empty fork")
    total = [ZERO4] * 4
    for child in tree:
        profile = _four(child, ordered)
        for r in range(4):
            total[r] = accumulate4(total[r], edge4(profile, r, ordered))
    return tuple(total)


def best4(profile, root="free"):
    best = min(profile[i][0] for i in roots(root, 4))
    ensure(best < GAP, "no valid history")
    return best, tuple(
        sorted(
            (r, *vector) for r in roots(root, 4) if profile[r][0] == best for vector in profile[r][1]
        )
    )


def bits(mask):
    while mask:
        flag = mask & -mask
        yield flag.bit_length() - 1
        mask -= flag


@lru_cache(maxsize=16384)
def convolve(a, b):
    if a.bit_count() > b.bit_count():
        a, b = b, a
    result = 0
    for k in bits(a):
        result |= b << k
    return result


@lru_cache(maxsize=16384)
def shift_range(mask, lo, hi):
    """Union of mask shifted by every integer from lo to hi, inclusive."""
    if hi < lo:
        return 0
    width = 1
    while width < hi - lo + 1:
        delta = min(width, hi - lo + 1 - width)
        mask |= mask << delta
        width += delta
    return mask << lo


@lru_cache(maxsize=8192)
def refine(children):
    """Score-generating polynomials for all independent daughter refinements.

    The first three bit sets track the possible best scores grouped by the
    optimal free-root label set {0}, {1} or {0,1}. The final two set the node
    itself to 0 or 1, retaining all possible *per-tree* best scores.
    """
    ensure(children, "empty internal node")
    counts = {(0, 0): 1}
    for sub in children:
        updated = {}
        for state, mask in enumerate(sub[:3]):
            if not mask:
                continue
            for (x, y), scores in counts.items():
                key = (x + (state == 0), y + (state == 1))
                updated[key] = updated.get(key, 0) | convolve(mask, scores)
        counts = updated
    out = [0] * 5
    for (a, b), s in counts.items():
        if a and b:
            # A cancellation consumes one singleton arm of each colour.
            # To leave a singleton at the root one extra arm must survive.
            for k in range(3):
                out[k] |= shift_range(s, 1, min(a - int(k == 0), b - int(k == 1)))
        else:
            out[0 if a else 1 if b else 2] |= s
        for p, (same, opp) in enumerate(((a, b), (b, a))):
            low = 0 if not opp else min(2, opp) if opp == len(children) else 1
            high = min(opp, same + 2)
            out[3 + p] |= shift_range(s, low, high)
    return tuple(out)


def achievable(tree):
    validate(tree, 2)
    return _achievable(tree)


@lru_cache(maxsize=8192)
def _achievable(tree):
    if not isinstance(tree, tuple):
        check_leaf(tree, 2)
        return (int(tree == 0), int(tree == 1), int(tree is None), int(tree != 1), int(tree != 0))
    return refine(tuple(_achievable(child) for child in tree))


def scores(tree, root):
    p = achievable(tree)
    return tuple(bits(p[0] | p[1] | p[2] if root == "free" else p[3 + roots(root)[0]]))


def compact(vectors):
    return "|".join(",".join(map(str, t)) for t in sorted(vectors))
