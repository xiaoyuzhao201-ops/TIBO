"""G62. Partition positions by which binary optima they allow, without weighting by resolutions."""

from functools import lru_cache, reduce
from itertools import product

from .character import RATES, ROOTS
from .placement_dp import ZERO, combine, insert, terminal, transmit, winners
from .resolution_count import local
from .resolution_domains import setup
from .systematics import ensure


def leaf(x, rates):
    m = terminal([x], rates)
    return (m, (m,))


@lru_cache(maxsize=32768)
def power_merge(groups, rates, root):
    """Powerset lift of the conditional edge-message recurrence.

    For one given placement each child's refinements can be chosen
    independently. The multiset contains a separate item per child,
    including all leaves of every multi-leaf block.
    """
    strict = reduce(combine, (base for base, opts in groups), ZERO)
    if not root:
        strict = transmit(strict, rates)
    reach = set()
    families = {
        tuple(sorted(combination)) for combination in product(*(opts for base, opts in groups))
    }
    for f in families:
        reach.update(local(f, rates, root))
    ensure(reach, "empty refinement set")
    return strict, tuple(sorted(reach))


def distribution(space, obs, cost):
    kids, fixed, mobile, code = setup(space, obs)
    rates = RATES[cost]

    def direct(units):
        return tuple(sorted(leaf(obs.get(u), rates) for u in units))

    block = {b: direct(us) for b, us in space.blocks.items()}
    carry = {}
    largest = 0
    for n in reversed(space.parent):
        bag = {(0, direct(fixed[n])): (1, 0)}
        for child in kids[n]:
            new = {}
            sub = carry.pop(child)
            for (m, terms), (count, i) in bag.items():
                for (mask, item), (num, j) in sub.items():
                    if not m & mask:
                        insert(new, (m | mask, tuple(sorted((*terms, item)))), count * num, i + j)
            bag = new
        for flag, b, index in mobile[n]:
            new = {}
            for (mask, family), (num, i) in bag.items():
                if index or mask & flag:
                    insert(new, (mask if index else mask ^ flag, family), num, i)
                if not mask & flag:
                    insert(
                        new,
                        (mask | flag if index else mask, tuple(sorted(family + block[b]))),
                        num,
                        i + index,
                    )
            bag = new
        last = carry[n] = {}
        for (mask, family), (num, i) in bag.items():
            summary = power_merge(family, rates, n == space.root)
            insert(last, (mask, summary), num, i)
        largest = max(largest, len(bag), len(last))
    ensure(
        len(carry) == 1
        and all(a == 0 for a, key in last)
        and sum(n for n, i in last.values()) == space.count,
        "layout coverage",
    )
    out = {root: {} for root in ROOTS}
    for (_, (hard, possible)), (n, idx) in last.items():
        for root in ROOTS:
            key = winners(hard, root, rates)
            reach = tuple(sorted({winners(v, root, rates) for v in possible}))
            ensure(max(k for k, vec in reach) <= key[0], "refinement raises score")
            insert(out[root], (key, reach), n, idx)
    return out, largest
