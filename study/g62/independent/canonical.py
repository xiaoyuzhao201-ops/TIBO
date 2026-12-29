"""Distinct labeled trees by following the local branch containing all required children.

Unlike the upward count, this counts violations by the FIRST binary split.
When one side consists entirely of movable leaves, test whether the other
side is an allowed smaller clade. If not, propagate only along that side.
Triple-check that a bundle moves all of its named leaves together.
"""

from collections import Counter
from functools import lru_cache
from itertools import product

from .pareto import attach, check, refinements, solve


@lru_cache(maxsize=4096)
def split_table(leaves, forbidden):
    """Possible sides containing no required child, grouped by equal continuation."""
    m = len(leaves)
    states = Counter()
    all_bits = (1 << m) - 1
    for removed in range(1, 1 << m):
        left = all_bits ^ removed
        other = tuple(v for i, v in enumerate(leaves) if removed >> i & 1)
        keep = tuple(i for i in range(m) if left >> i & 1)
        rest = tuple(leaves[i] for i in keep)
        if left in forbidden:
            # The clade on the left is already a witness. Do not count
            # any additional admissible clades nested below it.
            next_step = None
        else:
            next_step = frozenset(
                sum(1 << j for j, i in enumerate(keep) if k >> i & 1)
                for k in forbidden
                if not k & removed
            )
            if not next_step:
                continue
        states[other, rest, next_step] += 1
    return tuple(states.items())


@lru_cache(maxsize=32768)
def bad(required, leaves, forbidden):
    """Binary trees in which a proper branch matches a legal smaller membership."""
    table = Counter()
    for (aside, remaining, targets), w in split_table(leaves, forbidden):
        subtree = (
            refinements(tuple(sorted(required + remaining)))
            if targets is None
            else bad(required, remaining, targets)
        )
        for f, n in subtree:
            for g, r in refinements(aside):
                table[attach(f, g)] += w * n * r
    return tuple(table.items())


@lru_cache(maxsize=32768)
def keep(required, leaves, forbidden):
    check(len(required) >= 2, "insufficient fixed daughters")
    table = Counter(dict(refinements(tuple(sorted(required + leaves)))))
    table.subtract(dict(bad(required, leaves, forbidden)))
    check(min(table.values()) >= 0 and max(table.values()) > 0, "impossible top split count")
    return tuple((v, k) for v, k in table.items() if k)


@lru_cache(maxsize=256)
def select_piece(group, broken):
    """Right-side leaves, intact bundle retained, and residual forbidden leaves."""
    out = Counter()
    for choice in product((False, True), repeat=len(group)):
        rest = tuple(v for v, t in zip(group, choice, strict=True) if not t)
        removed = tuple(v for v, t in zip(group, choice, strict=True) if t)
        if not broken and not removed:
            out[(), (group,), ()] += 1
        else:
            out[removed, (), rest] += 1
    return tuple(out.items())


@lru_cache(maxsize=2048)
def bundled_splits(bundles, fragments):
    """Collect equal split patterns. A partially cut bundle can never be restored.

    Its remaining leaves must ALL disappear before a valid descendant
    can occur. Their former bundle names no longer affect this descent.
    """
    states = {((), (), ()): 1}
    for block, broken in [*((b, False) for b in bundles), *(((v,), True) for v in fragments)]:
        dest = Counter()
        for (r, m, f), count in states.items():
            for (right, whole, rest), number in select_piece(block, broken):
                dest[
                    tuple(sorted(r + right)), tuple(sorted(m + whole)), tuple(sorted(f + rest))
                ] += count * number
        states = dest
    check(
        sum(states.values()) == 1 << (sum(map(len, bundles)) + len(fragments)),
        "bundle split multiplicity",
    )
    return tuple((k, n) for k, n in states.items() if k[0])


@lru_cache(maxsize=32768)
def broken_path(required, bundles, fragments):
    table = Counter()
    for (aside, left, unfinished), w in bundled_splits(bundles, fragments):
        if unfinished:
            subtree = broken_path(required, left, unfinished)
        else:
            whole = tuple(x for b in left for x in b)
            subtree = refinements(tuple(sorted(required + whole)))
        for f, n in subtree:
            for g, r in refinements(aside):
                table[attach(f, g)] += w * n * r
    return tuple(table.items())


@lru_cache(maxsize=32768)
def unlinked(required, bundles):
    check(len(required) >= 2, "missing daughters")
    leaves = tuple(x for b in bundles for x in b)
    table = Counter(dict(refinements(tuple(sorted(required + leaves)))))
    table.subtract(dict(broken_path(required, bundles, ())))
    check(min(table.values()) >= 0 and max(table.values()) > 0, "bad unlinked count")
    return tuple((v, k) for v, k in table.items() if k)


def rectangles(opts):
    """Fix coordinates that vary across the independent G57 rectangles.

    For these few blocks, test an upward move by querying full tuples
    across ALL regions, never by assuming that the current box suffices.
    All other choices are identical between boxes.
    """
    first = next(iter(opts.values()))
    special = sorted(b for b in first if len({v[b] for v in opts.values()}) > 1)
    if not special:
        check(len(opts) == 1, "identical input boxes")
        yield first, {}, frozenset()
        return
    vectors = [xs for rect in opts.values() for xs in product(*(sorted(rect[b]) for b in special))]
    choices = frozenset(vectors)
    check(len(vectors) == len(choices), "overlapping placement regions")
    for values in vectors:
        select = dict(zip(special, values, strict=True))
        yield first | {b: frozenset([n]) for b, n in select.items()}, select, choices


def policy(parent, rect, focus, coordinates):
    @lru_cache(None)
    def split(node, keys):
        v = parent[node]
        forced = []
        moves = []
        for b in keys:
            if b in focus or v in rect[b]:
                moves.append(b)
            else:
                forced.append(b)
        if not focus or not focus.keys() & set(moves):
            return tuple(forced), tuple(moves), None
        patterns = [0]
        for i, b in enumerate(moves):
            patterns.extend([x | 1 << i for x in patterns])
        allowed = []
        mapping = {b: 1 << i for i, b in enumerate(moves)}
        for subset in patterns[1:]:
            if (
                focus
                and tuple(v if mapping.get(b, 0) & subset else n for b, n in focus.items())
                not in coordinates
            ):
                continue
            allowed.append(subset)
        return tuple(forced), tuple(moves), tuple(allowed)

    @lru_cache(None)
    def prescribe(node, keys, pack):
        forced, moves, allowed = split(node, keys)
        tags = dict(zip(keys, pack, strict=True))
        mandatory = tuple(x for b in forced for x in tags[b])
        if moves and (allowed is None or len(allowed) == (1 << len(moves)) - 1):
            return mandatory, tuple(sorted(tuple(sorted(tags[b])) for b in moves)), None
        if not moves:
            return mandatory, (), frozenset()
        mobile = tuple(sorted((x, 1 << j) for j, b in enumerate(moves) for x in tags[b]))
        forbidden = frozenset(
            sum(1 << i for i, (v, b) in enumerate(mobile) if not b & mask) for mask in allowed
        )
        return mandatory, tuple(x for x, i in mobile), forbidden

    def handle(n, chosen, payload, permanent):
        base, leaves, forbidden = prescribe(n, tuple(chosen), tuple(payload[b] for b in chosen))
        if forbidden is None:
            check(parent[n], "shrinking original root")
            return unlinked(tuple(sorted(permanent + base)), leaves)
        if forbidden:
            check(parent[n], "shrinking actual root")
            return keep(tuple(sorted(permanent + base)), leaves, forbidden)
        return refinements(tuple(sorted(permanent + base + leaves)), bool(parent[n]))

    return handle


def result(structure, obs):
    parent, anchors, blocks, domains = structure
    mixed = Counter()
    for rect, focus, valid in rectangles(domains):
        rule = policy(parent, rect, focus, valid)
        table, peak, calls = solve(parent, anchors, blocks, rect, obs, rule)
        mixed.update(dict(table))
    return mixed
