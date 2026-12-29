"""G62. Count labeled, unordered binary resolutions in a conditional parsimony algebra.

An edge message is (cost0, gains0, cost1, gains1) to an outside parent.
The gains are bit sets, never counts of tied assignments. A stem message
is transmitted over one real edge. A root message has no such edge.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb, prod

from .placement_dp import ZERO, combine, terminal, transmit
from .systematics import ensure


@lru_cache(maxsize=None)
def resolutions(d):
    """The isolated and empty cases have one formal completion when compressed."""
    ensure(type(d) is int and d >= 0, "negative arity")
    return prod(range(1, 2 * d - 2, 2))


def grafts(m, hidden, root):
    """Return counts per marked skeleton, separately for a surviving or suppressed root.

    For j marked or already inserted terminals there are 2j-2 ordinary
    edges and one possible new root. A prescribed order of invisible tip
    insertion is inverted uniquely by removing tips in reverse order.
    """
    ensure(m >= 0 and hidden >= 0, "bad arity")
    d = m + hidden
    total = resolutions(d) // resolutions(m)
    if not root or m == 0:
        return total, 0
    if m == 1:
        return 0, total
    alive = prod(2 * j - 2 for j in range(m, d))
    return alive, total - alive


@lru_cache(maxsize=262144)
def canonical(v):
    """Factor parent-independent score and gains, keeping both residual bit sets."""
    a, x, b, y = v
    k = min(a, b)
    lo = ((x | y) & -(x | y)).bit_length() - 1
    ensure(x > 0 and y > 0, "unreachable message")
    return k, lo, (a - k, x >> lo, b - k, y >> lo)


def expand(v, score, gains):
    a, x, b, y = v
    return a + score, x << gains, b + score, y << gains


def detach(keys):
    base = gains = silent = 0
    family = []
    for v in keys:
        k, g, w = canonical(v)
        base += k
        gains += g
        if w == ZERO:
            silent += 1
        else:
            family.append(w)
    return base, gains, silent, tuple(sorted(family))


def divides(items):
    """Unordered split, orienting by the first distinguishable label, never by score."""
    value, freq = zip(*sorted(Counter(items).items()))
    first = freq[0] - 1
    ranges = [range(1, freq[0] + 1)] + [range(1 + n) for n in freq[1:]]
    for left in product(*ranges):
        if left == freq:
            continue
        right = tuple(n - a for n, a in zip(freq, left, strict=True))
        weight = comb(first, left[0] - 1) * prod(
            comb(n, k) for n, k in zip(freq[1:], left[1:], strict=True)
        )
        a = tuple(v for v, n in zip(value, left, strict=True) for _ in range(n))
        b = tuple(v for v, n in zip(value, right, strict=True) for _ in range(n))
        yield a, b, weight


@lru_cache(maxsize=65536)
def refine(family, rates, stem):
    """Return complete conditional score and tie distributions over a marked skeleton."""
    m = len(family)
    if m == 0:
        return ((ZERO, 1),)
    if m == 1:
        return ((family[0], 1),)
    first = family[0]
    if stem and family[-1] == first and first in (terminal([0], rates), terminal([1], rates)):
        return ((first, resolutions(m)),)
    counts = Counter()
    for a, b, weight in divides(family):
        left = refine(a, rates, True)
        right = refine(b, rates, True)
        for v, p in left:
            for w, q in right:
                result = combine(v, w)
                if stem:
                    result = transmit(result, rates)
                counts[result] += weight * p * q
    ensure(sum(counts.values()) == resolutions(m), "incomplete unordered resolutions")
    return tuple(sorted(counts.items()))


@lru_cache(maxsize=65536)
def forest(family, hidden, rates, root):
    """Add all neutral branches at one multifurcation, respecting the original root."""
    k = len(family)
    ensure(k + hidden >= 2, "non-branching target")
    alive, removed = grafts(k, hidden, root)
    out = Counter()
    for w, stem in ((alive, not root), (removed, True)):
        if w:
            for v, n in refine(family, rates, stem):
                out[v] += w * n
    ensure(sum(out.values()) == resolutions(k + hidden), "incorrect silent graft count")
    return tuple(sorted(out.items()))


def local(messages, rates, root=False):
    offset, shift, silent, family = detach(messages)
    return {expand(v, offset, shift): n for v, n in forest(family, silent, rates, root)}


def reset():
    refine.cache_clear()
    forest.cache_clear()
