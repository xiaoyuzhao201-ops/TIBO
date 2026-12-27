"""Exact equal-cost binary-character parsimony on rooted trees and soft refinements.

Leaves are 0, 1 or '?'. A tuple/list is a nonempty ordered list of children,
treated as unordered. A unary node retains its real edge. root=None frees the
root state. root=0 or 1 fixes the actual root (no artificial stem).
"""

from collections import Counter
from functools import cache
from itertools import product
from math import prod

INF = 10**12


def children(tree):
    if isinstance(tree, (list, tuple)):
        if not tree:
            raise ValueError("an internal node needs children")
        return tree
    if tree not in (0, 1, "?"):
        raise ValueError("unknown leaf")
    return ()


def root_states(root):
    if root not in (0, 1, None):
        raise ValueError("root")
    return (0, 1) if root is None else (root,)


def add_bits(a, b):
    """Bit i = i gains at this fixed total cost. Minkowski addition."""
    if a.bit_count() > b.bit_count():
        a, b = b, a
    result = 0
    while a:
        low = a & -a
        result |= b << (low.bit_length() - 1)
        a ^= low
    return result


def select(values):
    best = (INF, 0)
    for score, possible in values:
        if score < best[0]:
            best = score, possible
        elif score == best[0]:
            best = score, possible | best[1]
    return best


def add(x, y):
    if not x[1] or not y[1]:
        return INF, 0
    return x[0] + y[0], add_bits(x[1], y[1])


def change(x, parent, n):
    if not x[1]:
        return INF, 0
    return x[0] + n, x[1] << (n if parent == 0 else 0)


def conditional(tree, soft):
    """Root-constrained minimal score and all tied gain counts for both states."""
    arms = children(tree)
    if not arms:
        return tuple((0, 1) if tree in (p, "?") else (INF, 0) for p in (0, 1))
    if soft:
        # Delay the local cost until we know which child root states occurred.
        masks = {0: (0, 1)}
        for child in arms:
            options = conditional(child, True)
            nxt = {}
            for mask, x in masks.items():
                for i, z in enumerate(options):
                    if not z[1]:
                        continue
                    key = mask | (1 << i)
                    nxt[key] = select((nxt.get(key, (INF, 0)), add(x, z)))
            masks = nxt

        def fixed(p):
            def penalty(m):
                if m == 1 << p:
                    return 0
                return 1 if m == 3 or len(arms) == 1 else 2

            return select(change(v, p, penalty(m)) for m, v in masks.items())

        return fixed(0), fixed(1)
    answer = [(0, 1), (0, 1)]
    for child in arms:
        pair = conditional(child, False)
        for p in (0, 1):
            other = change(pair[1 - p], p, 1)
            answer[p] = add(answer[p], select((pair[p], other)))
    return tuple(answer)


def unpack(score, bits):
    while bits:
        low = bits & -bits
        gains = low.bit_length() - 1
        yield gains, score - gains
        bits ^= low


def minimum(tree, root=None, soft=False):
    """Return (optimum, frozenset((gains, losses), ...)) or None if infeasible."""
    pair = conditional(tree, soft)
    cost, mask = select(pair[p] for p in root_states(root))
    return (cost, frozenset(unpack(cost, mask))) if mask else None


def extrema_profile(tree):
    """Per free Fitch class: min and max score. Also both fixed-root extrema."""
    arms = children(tree)
    if not arms:
        s = 2 if tree == "?" else tree
        return {s: (0, 0)}, tuple((0, 0) if s in (2, p) else None for p in (0, 1))
    # d=a-b. The minimum needs sum of child costs; maximum uses twice
    # that sum plus a+b, so the remaining term depends only on d.
    states = {(0, 0, 0, False): (0, 0)}
    for child in arms:
        options = extrema_profile(child)[0]
        nxt = {}
        for (d, a, b, n), (lo, hi) in states.items():
            for s, (x, y) in options.items():
                index = (
                    d + (s == 0) - (s == 1),
                    min(2, a + (s == 0)),
                    min(2, b + (s == 1)),
                    n or s == 2,
                )
                u, v = nxt.get(index, (INF, -INF))
                nxt[index] = (min(lo + x, u), max(hi + 2 * y + (s != 2), v))
        states = nxt
    classes = {}
    fixed = [(INF, -INF), (INF, -INF)]
    for (d, a, b, n), (lo, hi) in states.items():
        both = int(a > 0 and b > 0)
        labels = (0, 1, 2) if both else ((0,) if a else (1,) if b else (2,))
        for s in labels:
            x, y = int(s == 0), int(s == 1)
            if a < x + both or b < y + both:
                continue
            u, v = classes.get(s, (INF, -INF))
            classes[s] = (min(u, lo + both), max(v, (hi - x - y - abs(d - x + y)) // 2))
        for p, (same, opp, delta) in enumerate(((a, b, d), (b, a, -d))):
            u, v = fixed[p]
            low = (
                lo
                + int(opp > 0)
                + int(opp > 0 and not same and not n and len(arms) > 1)
            )
            high = (hi + 2 - abs(delta + 2)) // 2
            fixed[p] = min(u, low), max(v, high)
    return classes, tuple(fixed)


def extrema(tree, root=None):
    """Min and max over the *optimal costs* of the individual binary refinements."""
    root_states(root)
    classes, fixed = extrema_profile(tree)
    if root is not None:
        return fixed[root]
    return min(v[0] for v in classes.values()), max(v[1] for v in classes.values())


class RefinementLimit(ValueError):
    """Only the all-per-refinement vector path may require an explicit size limit."""


# The first six spectra are M0,M1,Y0,Y1,X0,X1. M = singleton with matching
# parent; Y = singleton with opposite parent; X = neutral with indicated parent.
# R0,R1 follow, with the true root forced and no entering edge.
def merge(*spectra):
    out = {}
    for spec in spectra:
        for cost, mask in spec:
            out[cost] = out.get(cost, 0) | mask
    return tuple(sorted(out.items()))


def cross(x, y):
    out = {}
    for s, a in x:
        for t, b in y:
            out[s + t] = out.get(s + t, 0) | add_bits(a, b)
    return tuple(sorted(out.items()))


def binary(x, y):
    w = [()] * 8
    for p in (0, 1):
        n = 4 + p
        other = 2 + 1 - p
        w[p] = merge(cross(x[p], y[p]), cross(x[p], y[n]), cross(x[n], y[p]))
        w[n] = merge(cross(x[n], y[n]), cross(x[p], y[other]), cross(x[other], y[p]))
        defer = merge(cross(x[other], y[n]), cross(x[n], y[other]))
        w[6 + p] = merge(w[p], w[n], defer, cross(x[other], y[other]))
        w[other] = defer
    for p in (0, 1):
        w[2 + p] = merge(w[2 + p], tuple((cost + 1, bits << p) for cost, bits in w[p]))
    return tuple(w)


def atom(state):
    out = [()] * 8
    if state == "?":
        out[4] = out[5] = out[6] = out[7] = ((0, 1),)
    else:
        out[state] = out[6 + state] = ((0, 1),)
        out[2 + state] = ((1, 1 << state),)
    return tuple(out)


def orientations(lo, hi, p, needed=1):
    # For total k, all directions with at least 'needed' flips away from p.
    if lo > hi:
        return ()
    return tuple(
        (k, ((1 << (k - needed + 1)) - 1) << (needed if p == 0 else 0))
        for k in range(lo, hi + 1)
        if k >= needed
    )


def star(a, b, n):
    """All optimal spectra for an unordered star of 0,1,? leaves; degree >= 2."""
    if a + b + n < 2:
        raise ValueError("star degree")
    out = [()] * 8
    for p, (same, opp) in enumerate(((a, b), (b, a))):
        if same:
            out[p] = orientations(1, min(same - 1, opp), p) if opp else ((0, 1),)
        if same and opp:
            out[4 + p] = orientations(1, min(same, opp), p)
        elif not same and not opp:
            out[4 + p] = ((0, 1),)
        if opp:
            out[2 + 1 - p] = orientations(2 if same else 1, min(same + 1, opp), p)
        if not opp:
            out[6 + p] = ((0, 1),)
        else:
            out[6 + p] = merge(
                orientations(1, min(same, opp), p),
                orientations(same + 1, min(same + 1, opp), p, 1 if n else 2),
                orientations(same + 2, min(same + 2, opp), p, 2),
            )
    return tuple(out)


def multiset(profiles, limit):
    frequencies = Counter(p[:6] for p in profiles)
    kinds = list(frequencies)
    counts = tuple(frequencies.values())
    bound = prod((k + 1) * (k + 2) // 2 for k in counts)
    if limit is not None and bound > limit:
        raise RefinementLimit(
            f"{len(profiles)} children, split bound {bound} > {limit}"
        )

    @cache
    def fold(c):
        if sum(c) == 1:
            return (*kinds[c.index(1)], (), ())
        out = [()] * 8
        for x in product(*(range(z + 1) for z in c)):
            if not any(x):
                continue
            y = tuple(z - t for z, t in zip(c, x, strict=True))
            if x > y:
                continue
            pair = binary(fold(x), fold(y))
            for i in range(8):
                out[i] = merge(out[i], pair[i])
        return tuple(out)

    result = fold(counts)
    fold.cache_clear()
    return result


# Each terminal choice records f0,f1,y0,y1,flags. f counts singleton Fitch
# classes. y counts singleton histories that require an opposite parent. Flags
# 1,2,4 denote neutral terminals requiring 0, requiring 1, or admitting either.
def terminal_options(w):
    result = []
    for s in (0, 1):
        matching = dict(w[s])
        if matching:
            result.append(((1 - s, s, 0, 0, 0), w[s]))
        special = []
        for k, bits in w[2 + s]:
            normalized = (bits >> s) & ~matching.get(k - 1, 0)
            if normalized:
                special.append((k - 1, normalized))
        if special:
            result.append(((1 - s, s, 1 - s, s, 0), tuple(special)))
    a, b = map(dict, w[4:6])
    masks = [[], [], []]
    for k in sorted(a.keys() | b.keys()):
        x, y = a.get(k, 0), b.get(k, 0)
        for out, bits in zip(masks, (x & ~y, y & ~x, x & y), strict=True):
            if bits:
                out.append((k, bits))
    for flag, terms in zip((1, 2, 4), masks, strict=True):
        if terms:
            result.append(((0, 0, 0, 0, flag), tuple(terms)))
    return result


def increments(sig, p, r, n, u):
    # An effective change towards s either starts a new monochromatic
    # component, or is charged to an opposite-facing terminal of class s.
    # For fixed total k the attainable changes away from p form an interval.
    q = 1 - p
    same, opp = sig[p], sig[q]
    yp, yq = sig[p + 2], sig[q + 2]
    forced_q = sig[4] & (1 << q)
    can_p = sig[4] & (4 | (1 << p))
    for k in range(yp + max(u, yq), min(same - r + u, opp) + 1):
        lo = max(u, yq + int(opp > k or k > yq or bool(forced_q)))
        hi = k - yp
        if lo == u and ((n and not can_p) or (not r and same > k - u and hi == u)):
            lo += 1
        if hi >= lo:
            gain = lo if not p else k - hi
            yield k, ((1 << (hi - lo + 1)) - 1) << gain


def counted(profiles, limit=None):
    pool = {(0, 0, 0, 0, 0): {0: 1}}
    for options in sorted(map(terminal_options, profiles), key=len):
        nxt = {}
        for (a, b, c, d, flags), spec in pool.items():
            for (e, f, g, h, bit), terms in options:
                sig = a + e, b + f, c + g, d + h, flags | bit
                out = nxt.setdefault(sig, {})
                for k, bits in terms:
                    for j, values in spec.items():
                        out[j + k] = out.get(j + k, 0) | add_bits(bits, values)
        pool = nxt
        if limit is not None and sum(map(len, pool.values())) > limit:
            raise RefinementLimit("aggregate terminal-state limit")
    outputs = [{} for _ in range(8)]
    for sig, spec in pool.items():
        for p in (0, 1):
            for target, r, n, u in (
                (p, 1, 0, 0),
                (4 + p, 0, 1, 0),
                (3 - p, 0, 0, 1),
                (6 + p, 0, 1, 1),
                (6 + p, 0, 0, 2),
            ):
                out = outputs[target]
                for k, bits in increments(sig, p, r, n, u):
                    for j, values in spec.items():
                        out[j + k] = out.get(j + k, 0) | add_bits(bits, values)
    w = [tuple(sorted(row.items())) for row in outputs]
    for p in (0, 1):
        w[p + 6] = merge(w[p + 6], w[p], w[4 + p])
    return tuple(w)


def balanced(profiles, limit=None):
    # Every singleton with a matched parent either stands at a cancellation
    # or is reserved to support a monochromatic component. Y terminals are
    # charged at the terminal itself. X terminals supply a neutral branch.
    terms = []
    cost0 = gain0 = gain_range = 0
    for w in profiles:
        options = [
            (i, score, gain)
            for i, row in enumerate(w[:6])
            for score, bits in row
            for gain, _ in unpack(score, bits)
        ]
        floor = min(s for i, s, g in options)
        low = min(g for i, s, g in options)
        cost0 += floor
        gain0 += low
        gain_range += max(g for i, s, g in options) - low
        terms.append([(i, s - floor, g - low) for i, s, g in options])
    width = gain_range + 3

    def pack(options):
        groups = {}
        for idx, c, g in options:
            groups.setdefault(idx, []).append(c * width + g)
        return groups

    # Limiting the two balance coordinates by what the remaining children
    # can achieve prevents an artificial explosion on uniform terminal sets.
    options = sorted(
        (pack(group) for group in terms), key=lambda w: len(w) + (0 in w) + (1 in w)
    )
    remain = [sum(i in group for group in options) for i in range(4)]
    state = {(0, 0, 0, 0, 0, 0): 1}
    for actions in options:
        for i in range(4):
            remain[i] -= int(i in actions)
        lower0, upper0 = -2 - remain[0], 1 + remain[3]
        lower1, upper1 = -2 - remain[1], 1 + remain[2]
        nxt = {}

        def put(
            key, x, lower0=lower0, lower1=lower1, upper0=upper0, upper1=upper1, nxt=nxt
        ):
            if lower0 <= key[0] <= upper0 and lower1 <= key[1] <= upper1:
                nxt[key] = nxt.get(key, 0) | x

        for (a, b, z, o, x, y), v in state.items():
            for i, offsets in actions.items():
                value = v << offsets[0]
                for d in offsets[1:]:
                    value |= v << d
                if i == 0:
                    put((a, b, min(2, z + 1), o, x, y), value)
                    put((a + 1, b, z, o, 2, y), value)
                elif i == 1:
                    put((a, b, z, min(2, o + 1), x, y), value)
                    put((a, b + 1, z, o, x, 2), value)
                elif i == 2:
                    put((a, b - 1, z, o, x, y), value)
                elif i == 3:
                    put((a - 1, b, z, o, x, y), value)
                elif i == 4:
                    put((a, b, z, o, max(x, 1), y), value)
                else:
                    put((a, b, z, o, x, max(y, 1)), value)
        state = nxt
        if limit is not None and len(state) > limit:
            raise RefinementLimit("balance state budget")
    out = [0] * 8
    for (a, b, z, o, x, y), mask in state.items():
        for p in (0, 1):
            q = 1 - p
            d = (a, b)
            op, oq = (z, o) if not p else (o, z)
            xp, xq = (x, y) if not p else (y, x)
            for target, r, n, u in (
                (p, 1, 0, 0),
                (4 + p, 0, 1, 0),
                (2 + q, 0, 0, 1),
                (6 + p, 0, 1, 1),
                (6 + p, 0, 0, 2),
            ):
                gp = d[q]
                gq = d[p] + u
                if gp not in (0, 1) or gq not in (0, 1):
                    continue
                if r and not op or n and not xp:
                    continue
                if gp:
                    if r or xp == 2 or op < 2:
                        continue
                elif not r and xp != 2 and op:
                    continue
                if gq:
                    if not oq or oq == 1 and not xq:
                        continue
                elif oq or xq:
                    continue
                out[target] |= mask << ((gp + gq) * width + (gp if p else gq))
    out[6] |= out[0] | out[4]
    out[7] |= out[1] | out[5]

    def unpacked(v):
        cost = cost0
        low = (1 << width) - 1
        while v:
            row = v & low
            if row:
                yield cost, row << gain0
            cost += 1
            v >>= width

    return tuple(tuple(unpacked(v)) for v in out)


def profile(tree, limit=1000000, use_star=True, method="balanced"):
    arms = children(tree)
    if not arms:
        return atom(tree)
    if len(arms) == 1:
        w = profile(arms[0], limit, use_star, method)
        return (*w[:6], *(merge(w[p], w[3 - p], w[4 + p]) for p in (0, 1)))
    if use_star and all(not children(t) for t in arms):
        count = Counter(arms)
        return star(count[0], count[1], count["?"])
    profiles = [profile(child, limit, use_star, method) for child in arms]
    if len(profiles) == 2:
        return binary(*profiles)
    return {"split": multiset, "counted": counted, "balanced": balanced}[method](
        profiles, limit
    )


def per_refinement(tree, root=None, limit=1000000, use_star=True, method="balanced"):
    """All optimal (gains,losses) per individual refinement, grouped by score.

    Each score maps to a bit mask of gain counts. No tree multiplicities.
    """
    root_states(root)
    x = profile(tree, limit, use_star, method)
    return dict(merge(x[0], x[1], x[4], x[5]) if root is None else x[6 + root])
