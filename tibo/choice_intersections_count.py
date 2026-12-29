"""Exact joint counts with one choice per panel, preserving choices across all pairs."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import prod

from .choice_intersections_input import describe
from .root_domains_compare import amount, overlap
from .sensitivity_results import PANELS
from .systematics import ensure


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def conflict(first, second, adjacency):
    for left in sorted(first.kept):
        right = second.kept & adjacency[left]
        if right:
            return left, min(right)
    return None


def shared(first, second):
    return (first.kept & second.dropped) | (first.dropped & second.kept)


class Join:
    """Pairwise relations determine compatible tuples, without a Cartesian scan.

    Each recursive step chooses one plan and intersects all later masks
    with its compatibility row. Only the remaining masks affect the suffix.
    """

    def __init__(self, groups, accepts):
        self.groups = groups
        self.all = {p: (1 << len(v)) - 1 for p, v in groups.items()}
        self.maxima = {p: sum(1 << r.plan for r in v if r.maximum) for p, v in groups.items()}
        self.next = {
            (x.key, b): sum(1 << y.plan for y in groups[b] if accepts(x, y))
            for a, b in combinations(groups, 2)
            for x in groups[a]
        }

        @cache
        def count(state):
            if not state:
                return 1
            if len(state) == 1:
                return state[0][1].bit_count()
            return sum(count(after) for _, after in self.step(state))

        self.count = count

    def state(self, panels, *, maximum=False, forced=None):
        choices = self.maxima if maximum else self.all
        result = []
        for p in panels:
            allowed = choices[p]
            if forced is not None and forced.panel == p:
                allowed &= 1 << forced.plan
            result.append((p, allowed))
        return tuple(result)

    def step(self, state):
        (p, options), *rest = state
        for j in bits(options):
            x = self.groups[p][j]
            after = tuple((q, v & self.next[x.key, q]) for q, v in rest)
            if all(v for _, v in after):
                yield x, after

    def tuples(self, state):
        if not state:
            yield ()
            return
        for first, after in self.step(state):
            if self.count(after):
                for others in self.tuples(after):
                    yield (first, *others)


def local_domains(choices, locations, panels):
    """Pairwise overlap alone would not prove a joint point with three or more panels."""
    groups = [Counter(x.domain for x in choices[p]) for p in panels]
    for domains in product(*groups):
        projected = overlap([locations[d] for d in domains])
        if amount(projected):
            yield domains, projected, prod(g[d] for g, d in zip(groups, domains, strict=True))


def relations(plans, out):
    frame = plans.frame
    edges = set()
    matches = set()
    for p, q in combinations(PANELS, 2):
        for a, b in product(plans.choices[p], plans.choices[q]):
            key = a.key, b.key
            miss = shared(a, b)
            pair = conflict(a, b, plans.adjacency)
            n = amount(overlap([plans.locations[x.domain] for x in (a, b)]))
            if not miss:
                matches.add(key)
            if not pair:
                # A dropped atom has a retained opponent in that panel. If
                # another panel retains it, there must be a conflict.
                ensure(not miss and n, "inconsistent feasible pair")
                edges.add(key)
            out["pairs"].append(
                dict(
                    layer=frame.layer,
                    first=p,
                    plan_a=a.plan,
                    second=q,
                    plan_b=b.plan,
                    both_maximum=int(a.maximum and b.maximum),
                    consistent=int(not miss),
                    disagreement=describe(frame, min(miss)) if miss else "",
                    placements=n,
                    compatible=int(not pair),
                    left=describe(frame, pair[0]) if pair else "",
                    right=describe(frame, pair[1]) if pair else "",
                )
            )
    physical = Join(plans.choices, lambda a, b: (a.key, b.key) in edges)
    consistent = Join(plans.choices, lambda a, b: (a.key, b.key) in matches)
    return physical, consistent


def coverage(plans, subset):
    all_terms = frozenset.union(*(plans.active[p] for p in subset))
    edges = {e for e in plans.graph if set(e) <= all_terms}
    own = set.union(*(plans.local_conflicts[p] for p in subset))
    return dict(
        conflicts=len(edges),
        cross_only=len(edges - own),
        covering=",".join(p for p in subset if plans.local_conflicts[p] == edges),
    )


def combinations_table(plans, out):
    physical, consistent = relations(plans, out)
    layer = plans.frame.layer
    for mask in range(1, 1 << len(PANELS)):
        subset = tuple(PANELS[i] for i in bits(mask))
        measures = coverage(plans, subset)
        total = prod(len(plans.choices[p]) for p in subset)
        common = consistent.count(consistent.state(subset))
        joint = physical.count(physical.state(subset))
        maximum = physical.count(physical.state(subset, maximum=True))
        nearby = sum(n for _, _, n in local_domains(plans.choices, plans.locations, subset))
        ensure(
            maximum <= joint <= min(common, nearby) <= max(common, nearby) <= total,
            "joint counting consistency",
        )
        ensure(measures["cross_only"] or common == joint, "unexplained crossing")
        out["subsets"].append(
            dict(
                layer=layer,
                mask=mask,
                panels=",".join(subset),
                total=total,
                consistent=common,
                local=nearby,
                compatible=joint,
                maximum=maximum,
                **measures,
            )
        )
        for p in subset:
            counts = Counter()
            for x in plans.choices[p]:
                number = physical.count(physical.state(subset, forced=x))
                counts[x.plan] = number
                out["support"].append(
                    dict(
                        layer=layer,
                        mask=mask,
                        panel=p,
                        plan=x.plan,
                        maximum=int(x.maximum),
                        domain=x.domain,
                        compatible=number,
                    )
                )
            ensure(sum(counts.values()) == joint, "lost choice in panel marginal")
    return physical
