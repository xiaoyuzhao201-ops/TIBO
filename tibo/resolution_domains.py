"""G62. Tree-by-tree score histograms with uncertain labeled attachment points."""

from collections import Counter, defaultdict

from .character import RATES, ROOTS
from .placement_dp import ZERO, insert, terminal, winners
from .resolution_count import canonical, detach, expand, forest, resolutions
from .systematics import ensure


def setup(space, obs):
    leaves = space.check()
    ensure(
        obs.keys() <= leaves and all(type(x) is int and x in (0, 1) for x in obs.values()),
        "invalid observations",
    )
    children = defaultdict(list)
    occupants = defaultdict(list)
    moving = defaultdict(list)
    for n, p in space.parent.items():
        if p:
            children[p].append(n)
    for u, n in space.anchors.items():
        occupants[n].append(u)
    code = {}
    base = 1
    for b in sorted(space.options):
        places = space.options[b]
        if len(places) == 1:
            occupants[places[0]].extend(space.blocks[b])
        else:
            bit = 1 << len(code)
            code[b] = base
            for j, n in enumerate(places):
                moving[n].append((bit, b, j * base))
            base *= len(places)
    ensure(base == space.count, "changed layout dimension")
    return children, occupants, moving, code


def assignment(space, code, number):
    ensure(0 <= number < space.count, "invalid assignment code")
    return {
        b: loc[(number // code[b]) % len(loc)] if b in code else loc[0]
        for b, loc in space.options.items()
    }


def degree_census(space):
    """Separate total by scalar arity-only sum-product on the position tree."""
    children, residents, moving, code = setup(space, {})
    fixed = {}
    for n in reversed(space.parent):
        table = {0: 1}
        for c in children[n]:
            dest = Counter()
            sub = fixed.pop(c)
            for m, value in table.items():
                for r, k in sub.items():
                    if not m & r:
                        dest[m | r] += value * k
            table = dest
        fixed_degree = len(residents[n]) + len(children[n])
        bucket = {(m, fixed_degree): v for m, v in table.items()}
        for bit, b, index in moving[n]:
            dest = Counter()
            for (m, d), v in bucket.items():
                if index or m & bit:
                    dest[m if index else m ^ bit, d] += v
                if not m & bit:
                    dest[m | bit if index else m, d + len(space.blocks[b])] += v
            bucket = dest
        ways = Counter()
        for (m, d), count in bucket.items():
            ensure(d >= 2, "lost original branch")
            ways[m] += count * resolutions(d)
        fixed[n] = ways
    ensure(len(fixed) == 1 and set(fixed[space.root]) == {0}, "open block at root")
    return fixed[space.root][0]


def apply(items, kids):
    table = {}
    for (old, a, b, h, f), (n, i) in items.items():
        for (used, message), (num, index) in kids.items():
            if old & used:
                continue
            c, g, w = canonical(message)
            if w == ZERO:
                new = (old | used, a + c, b + g, h + 1, f)
            else:
                new = (old | used, a + c, b + g, h, tuple(sorted((*f, w))))
            insert(table, new, n * num, i + index)
    return table


def absorb(table, bit, extra, index):
    out = {}
    cost, offset, hidden, marks = extra
    for (m, a, b, h, f), (k, i) in table.items():
        if m & bit:
            insert(out, (m if index else m ^ bit, a, b, h, f), k, i)
        else:
            if index:
                insert(out, (m, a, b, h, f), k, i)
            key = (
                m | bit if index else m,
                a + cost,
                b + offset,
                h + hidden,
                tuple(sorted(f + marks)),
            )
            insert(out, key, k, i + index)
    return out


def rate_pair(cost):
    rates = RATES[cost] if isinstance(cost, str) else cost
    ensure(
        isinstance(rates, tuple)
        and len(rates) == 2
        and all(type(x) is int and x > 0 for x in rates),
        "need positive integer costs",
    )
    return rates


def enumerate_trees(space, obs, cost):
    rates = rate_pair(cost)
    kids, fixed, mobile, code = setup(space, obs)

    def send(units):
        return detach(terminal([obs.get(u)], rates) for u in units)

    bits = {b: send(us) for b, us in space.blocks.items()}
    carry = {}
    peak = 0
    for node in reversed(space.parent):
        bag = {(0, *send(fixed[node])): (1, 0)}
        for child in kids[node]:
            bag = apply(bag, carry.pop(child))
        for bit, b, index in mobile[node]:
            bag = absorb(bag, bit, bits[b], index)
        peak = max(peak, len(bag))
        result = {}
        for (m, a, b, h, f), (k, r) in bag.items():
            for v, count in forest(f, h, rates, node == space.root):
                insert(result, (m, expand(v, a, b)), count * k, r)
        carry[node] = result
        peak = max(peak, len(result))
    ensure(len(carry) == 1 and result and all(m == 0 for m, v in result), "incomplete attachment")
    report = {root: {} for root in ROOTS}
    witnesses = defaultdict(dict)
    for (_, value), (k, rep) in result.items():
        for root in ROOTS:
            summary = winners(value, root, rates)
            insert(report[root], summary, k, rep)
            if rep == report[root][summary][1]:
                witnesses[root][summary] = value
    return report, witnesses, peak
