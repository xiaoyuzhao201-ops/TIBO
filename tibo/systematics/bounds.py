"""Sharp marginal bounds on the descendants of a sample-set MRCA.

Only positive rooted triples are imposed. An unresolved branch adds no
negative constraint. Witness must be the unconstrained Aho BUILD tree.
No rank, sequence label, support value or particular choice of resolution
is used by this module.
"""
from collections import defaultdict

from . import ensure


def least(profile, members, domain, pieces):
    """Smallest attainable clade containing members, starting at a BUILD vertex.

    Retain every component meeting the query. A solution on their union
    extends by putting this union and the other components under a new root.
    At the fixed point every possible root child touches the query. Thus
    every solution contains the entire fixed point at the MRCA.
    """
    while len(domain) > 1:
        selected = [p for p in pieces if not p.isdisjoint(members)]
        if len(selected) == len(pieces):
            return domain
        domain = frozenset.union(*selected)
        if len(domain) > 1:
            pieces = profile.parts(domain)
    return domain


def _partition(queries, pieces, other, targets, extra):
    """Separate queries split over several pieces from the ones to revisit."""
    if len(pieces) == 1:
        return {pieces[0]: queries} if queries else {}
    owners = {x: p for p in pieces for x in p}
    rest = defaultdict(list)
    for key in queries:
        members = targets[key]
        side = owners[next(iter(members))]
        if members <= side:
            rest[side].append(key)
        else:
            # For any y in other, two members and y now occupy three
            # distinct components. A fan puts y inside their MRCA.
            extra[key].update(other)
    return rest


def bounds(profile, witness, targets):
    """Return {key: (intersection, union)} over all displaying rooted trees.

    Each query is a nonempty set of leaf unit IDs. A common lower clade is
    attainable for each query separately. A union lists individual
    possibilities and need not be jointly attainable.
    """
    domain = profile.leaves
    ensure(witness.leaf.keys() == domain, "wrong witness universe")
    targets = {key: frozenset(xs) for key, xs in targets.items()}
    inside = defaultdict(list)
    limits = {}
    extra = defaultdict(set)
    for key, members in targets.items():
        ensure(members and members <= domain, "unknown or empty target")
        inside[witness.mrca(members)].append(key)

    tasks = []
    # All descendants of the witness MRCA are possible. Only leaf units
    # outside that subtree require a test. Each is in one sibling pair on
    # the way to the root. Singleton targets already have their exact set.
    for vertex in reversed(witness.pre):
        children = witness.children[vertex]
        if not children:
            for key in inside.pop(vertex, ()):
                limits[key] = targets[key], targets[key]
            continue
        group = frozenset(witness.descendants(vertex))
        pieces = [frozenset(witness.descendants(x)) for x in children]
        ensure(set(pieces) == set(profile.parts(group)), "not an unconstrained BUILD witness")
        pending = inside[vertex]
        for key in pending:
            limits[key] = least(profile, targets[key], group, pieces), group
        subqueries = [inside.pop(x, []) for x in children]
        if len(children) > 2:
            for left, a in enumerate(pieces):
                for right in range(left):
                    if subqueries[left] or subqueries[right]:
                        tasks.append((a, subqueries[left], pieces[right], subqueries[right]))
        for qs in subqueries:
            pending.extend(qs)

    # Restrict to the two components carrying the query and the outsider.
    # Restrictions cannot connect distinct components. Two components
    # remaining intact force the separation in every solution. Otherwise
    # partition the queries and iterate on the strictly smaller pairs.
    while tasks:
        a, aq, b, bq = tasks.pop()
        pieces = profile.parts(a | b)
        if len(pieces) == 2:
            ensure(set(pieces) == {a, b}, "restriction gained a connection")
            continue
        left = [p for p in pieces if p <= a]
        right = [p for p in pieces if p <= b]
        ensure(len(left) + len(right) == len(pieces), "invalid component restriction")
        lq = _partition(aq, left, b, targets, extra) if aq else {}
        rq = _partition(bq, right, a, targets, extra) if bq else {}
        for x in left:
            for y in right:
                if x in lq or y in rq:
                    tasks.append((x, lq.get(x, ()), y, rq.get(y, ())))
    return {key: (lo, hi | extra[key] if key in extra else hi)
            for key, (lo, hi) in limits.items()}
