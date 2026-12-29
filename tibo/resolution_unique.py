"""G62. Count each leaf-labeled rooted binary tree at its shallowest compatible placement.

A placement is canonical iff no original clade can shrink by passing a
nonempty subset of the directly attached blocks to its immediate parent.
The original anchor clades alone do not identify such a placement.
"""

from collections import Counter
from dataclasses import replace
from functools import lru_cache
from itertools import product
from math import prod

from .character import ROOTS
from .placement_dp import ZERO, terminal, winners
from .resolution_count import expand, local, resolutions
from .resolution_domains import apply, rate_pair, setup
from .systematics import ensure


def paths(s):
    ancestors = {}
    for n, p in s.parent.items():
        ancestors[n] = ancestors.get(p, frozenset()) | {n}
    return ancestors


def merge(parts):
    """Replace a disjoint union of boxes by independent domains and local restrictions.

    Only the coordinates whose domains vary between boxes need to be
    expanded. Verify on their full product, including forbidden tuples,
    that the per-vertex restrictions reproduce precisely the union.
    """
    s = parts[0]
    s.check()
    if len(parts) == 1:
        return s, {}
    for p in parts[1:]:
        p.check()
        ensure(
            (p.parent, p.anchors, p.blocks) == (s.parent, s.anchors, s.blocks),
            "different backbone or payload",
        )
    different = sorted(b for b in s.blocks if len({frozenset(p.options[b]) for p in parts}) > 1)
    options = s.options.copy()
    for b in different:
        options[b] = tuple(n for n in s.parent if any(n in p.options[b] for p in parts))
    space = replace(s, options=options)
    code = setup(space, {})[-1]
    flag = {b: 1 << j for j, b in enumerate(code)}
    ancestors = paths(space)
    locations = set()
    for p in parts:
        for a in product(*(p.options[b] for b in different)):
            ensure(a not in locations, "overlap of placement boxes")
            locations.add(a)
    ensure(
        len(locations) * prod(len(opts) for b, opts in options.items() if b not in different)
        == sum(p.count for p in parts),
        "lost global placements",
    )

    def mask(n, t):
        return sum(
            flag[b]
            for b, v in zip(different, t, strict=True)
            if n != options[b][0] and n in options[b] and n in ancestors[v]
        )

    rules = {}
    for n in space.parent:
        test = sum(flag[b] for b in different if n in options[b][1:])
        if not test:
            continue
        permitted = frozenset(mask(n, t) for t in locations)
        ensure(
            all(a & b in permitted for a in permitted for b in permitted), "intersection not closed"
        )
        if len(permitted) != 2 ** test.bit_count():
            rules[n] = test, permitted
    for t in product(*(options[b] for b in different)):
        ok = all(mask(n, t) in values for n, (_, values) in rules.items())
        ensure(ok == (t in locations), "local conditions do not reproduce union")
    return space, rules


def keep(groups, subset):
    return tuple(item for i, item in enumerate(groups) if subset >> i & 1)


def collapse(groups):
    return tuple(sorted(x for part in groups for x in part))


@lru_cache(maxsize=2048)
def partitions(groups, valid):
    """For each possible proper inner clade, restrict the family of allowed clades."""
    full = (1 << len(groups)) - 1
    terms = Counter()
    for subset in range(full) if valid is None else sorted(valid - {full}):
        sub = keep(groups, subset)
        others = collapse(keep(groups, full ^ subset))
        allowed = None
        if valid is not None:
            indices = keep(range(len(groups)), subset)
            allowed = frozenset(
                sum(1 << i for i, j in enumerate(indices) if k >> j & 1)
                for k in valid
                if not k & ~subset
            )
            if len(allowed) == 1 << len(indices):
                allowed = None
        terms[sub, others, allowed] += 1
    return tuple(terms.items())


@lru_cache(maxsize=65536)
def minimal(fixed, groups, valid, rates):
    """Subtract the disjoint classes specified by their unique smallest legal clade.

    For the contracted inner clade its edge message already includes one
    edge. That edge ends at the first new ancestral fork, not above it.
    """
    ensure(len(fixed) >= 2, "fewer than two mandatory children")
    all_kids = fixed + collapse(groups)
    table = Counter(local(all_kids, rates))
    for (sub, others, allowed), factor in partitions(groups, valid):
        for state, amount in minimal(fixed, sub, allowed, rates):
            for key, k in local((state, *others), rates).items():
                table[key] -= k * amount * factor
    ensure(
        table and all(k >= 0 for k in table.values()) and any(table.values()),
        "invalid clade subtraction",
    )
    return tuple((state, k) for state, k in table.items() if k)


@lru_cache(maxsize=4096)
def numeric(mandatory, sizes, valid):
    """Separate scalar check that ignores all edge states and costs."""
    total = resolutions(mandatory + sum(sizes))
    for (subset, others, allowed), factor in partitions(tuple((0,) * d for d in sizes), valid):
        total -= (
            factor
            * numeric(mandatory, tuple(map(len, subset)), allowed)
            * resolutions(1 + len(others))
        )
    ensure(total > 0, "invalid number of canonical trees")
    return total


def local_choices(m, mobile, unit_messages, rule):
    """Preserve directly movable bundles until the local clade test is finished."""
    required = tuple(unit_messages[b] for f, b, idx in mobile if not idx and not f & m)
    wanted = sum(f for f, b, idx in mobile if not idx)
    possible = sorted((unit_messages[b], f) for f, b, idx in mobile if idx and not f & m)
    for subset in range(1 << len(possible)):
        attached = keep(possible, subset)
        flags = tuple(f for bundle, f in attached)
        after = (m & ~wanted) | sum(flags)
        valid = None
        if rule:
            where, values = rule
            if after & where not in values:
                continue
            full = (1 << len(flags)) - 1
            valid = frozenset(
                n for n in range(full + 1) if (after ^ sum(keep(flags, full ^ n))) & where in values
            )
            if len(valid) == full + 1:
                valid = None
        yield after, collapse(required), tuple(group for group, f in attached), valid


def distinct(union, obs, cost, scalar=False):
    """Return per-tree counts, using no placement weight or state multiplicity."""
    space, rules = union
    rates = rate_pair(cost)
    kids, occupants, mobile, code = setup(space, obs)

    def send(us):
        return tuple(sorted(terminal([obs.get(u)], rates) for u in us))

    messages = {b: send(units) for b, units in space.blocks.items()}
    carry = {}
    for node in reversed(space.parent):
        bag = {(0, 0, 0, 0, ()): (1, 0)}
        for child in kids[node]:
            bag = apply(bag, carry.pop(child))
        by_mask = {}
        result = Counter()
        for (m, offset, shift, h, f), (k, i) in bag.items():
            if m not in by_mask:
                by_mask[m] = tuple(local_choices(m, mobile[node], messages, rules.get(node)))
            for mask, required, options, valid in by_mask[m]:
                fixed = tuple(sorted(send(occupants[node]) + required + f + (ZERO,) * h))
                if scalar:
                    q = numeric(len(fixed), tuple(map(len, options)), valid)
                    items = ((ZERO, q),)
                elif node == space.root:
                    ensure(not options and not mask, "incomplete root")
                    items = local(fixed, rates, True).items()
                else:
                    items = minimal(fixed, options, valid, rates)
                for value, count in items:
                    result[mask, expand(value, offset, shift)] += count * k
        carry[node] = {k: (v, 0) for k, v in result.items()}
    ensure(
        len(carry) == 1 and result and all(m == 0 for m, v in result),
        "incomplete canonical traversal",
    )
    if scalar:
        return sum(result.values())
    answer = {r: Counter() for r in ROOTS}
    for (m, value), n in result.items():
        for r in ROOTS:
            answer[r][winners(value, r, rates)] += n
    return answer
