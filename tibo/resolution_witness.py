"""Generate and validate a labeled binary realization for an exact G62 outcome."""

from collections import Counter
from functools import lru_cache
from itertools import product

from .character import frontiers
from .placement_dp import ZERO, combine, terminal, transmit, winners
from .resolution_count import canonical, detach, divides, expand, grafts, local, refine
from .resolution_domains import assignment, rate_pair, setup
from .systematics import ensure


def split_indices(family, indices, left):
    remaining = Counter(left)
    first = []
    other = []
    for v, i in zip(family, indices, strict=True):
        if remaining[v]:
            first.append(i)
            remaining[v] -= 1
        else:
            other.append(i)
    ensure(sum(remaining.values()) == 0, "missing subfamily")
    return first, other


@lru_cache(maxsize=32768)
def decompose(family, goal, rates, stem):
    for first, second, weight in divides(family):
        for x, count in refine(first, rates, True):
            for y, other in refine(second, rates, True):
                value = combine(x, y)
                if stem:
                    value = transmit(value, rates)
                if value == goal:
                    return first, second, x, y
    raise ValueError("unattainable split")


def unfold(family, indices, goal, rates, stem):
    if len(family) == 1:
        ensure(goal == family[0], "incorrect singleton")
        return indices[0]
    a, b, x, y = decompose(family, goal, rates, stem)
    idx_a, idx_b = split_indices(family, indices, a)
    return unfold(a, idx_a, x, rates, True), unfold(b, idx_b, y, rates, True)


def ladder(index):
    ensure(index, "no terminals to connect")
    result = index[0]
    for k in index[1:]:
        result = (result, k)
    return result


def resolve_at(messages, target, rates, root):
    """Each original child must occur once, even those with no conditional effect."""
    a, b, h, family = detach(messages)
    silent = []
    marked = []
    for i, v in enumerate(messages):
        normalized = canonical(v)[2]
        if normalized == ZERO:
            silent.append(i)
        else:
            marked.append((normalized, i))
    if not marked:
        ensure(target == expand(ZERO, a, b), "wrong neutral result")
        return ladder(silent)
    order = tuple(i for v, i in sorted(marked))
    alive, suppressed = grafts(len(family), h, root)
    for n, stem in ((alive, not root), (suppressed, True)):
        if not n:
            continue
        for v, num in refine(family, rates, stem):
            if expand(v, a, b) != target:
                continue
            core = unfold(family, order, v, rates, stem)
            if not silent:
                return core
            if root and not stem:
                return (core[0], (core[1], ladder(silent)))
            return core, ladder(silent)
    raise ValueError("unrealizable conditional history")


def replace(tree, labels):
    if isinstance(tree, tuple):
        return tuple(replace(child, labels) for child in tree)
    return labels[tree]


def skeleton(space, obs, cost, number):
    """For a fixed placement, remember one full combination per outgoing message."""
    _, _, _, radix = setup(space, obs)
    tree = space.realize(assignment(space, radix, number))
    rates = rate_pair(cost)
    trace = {}
    for n in reversed(tree.pre):
        children = tree.children[n]
        if not children:
            trace[n] = {terminal([obs.get(n)], rates): None}
            continue
        possibilities = {}
        terminal_sets = (sorted(trace[k]) for k in children)
        for pack in product(*terminal_sets):
            for v in local(pack, rates, n == tree.root):
                possibilities.setdefault(v, pack)
        trace[n] = possibilities
    return tree, trace


def realize(tree, trace, rates, target):
    def graft(n, v):
        children = tree.children[n]
        if not children:
            return n
        pack = trace[n][v]
        induced = resolve_at(pack, v, rates, n == tree.root)
        return replace(induced, [graft(k, w) for k, w in zip(children, pack, strict=True)])

    return graft(tree.root, target)


def check_refinement(realization, tree):
    """Every named leaf once; each original descendant set survives exactly."""
    groups = set()

    def names(t):
        if isinstance(t, tuple):
            ensure(len(t) == 2, "nonbinary")
            a, b = map(names, t)
            ensure(not a & b, "repeated named tip")
            k = a | b
            groups.add(k)
            return k
        ensure(t in tree.leaf, "unknown leaf")
        return frozenset((t,))

    all_units = names(realization)
    for n in tree.pre:
        if tree.children[n]:
            ensure(frozenset(tree.descendants(n)) in groups, "lost an original branch")
    ensure(all_units == tree.leaf.keys() and len(groups) + 1 == len(all_units), "lost leaf")
    return len(groups)


def newick(t):
    if not isinstance(t, tuple):
        return t
    return "(" + ",".join(map(newick, t)) + ")"


def witness(tree, trace, obs, cost, root, expected):
    rates = rate_pair(cost)
    value = next((v for v in sorted(trace[tree.root]) if winners(v, root, rates) == expected), None)
    ensure(value is not None, "absent outcome in proposed placement")
    result = realize(tree, trace, rates, value)
    check_refinement(result, tree)
    actual = frontiers(replace(result, {t: obs.get(t) for t in tree.leaf}))
    from fractions import Fraction

    from .choice_histories import evaluate

    score, options = evaluate(actual, root, Fraction(*rates))
    ensure((score * rates[1], options) == expected, "realized score or tie set changed")
    return newick(result) + ";"
