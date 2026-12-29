"""Solve the fixed G40 layer by upward and downward passes, without a SAT dependency."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import chain, product

from .history import check

POLICIES = (
    "baseline",
    "split",
    "split_deferred",
    "split_exclude",
    "all",
    "all_deferred",
    "all_exclude",
)


@dataclass(slots=True)
class Outcome:
    active: frozenset
    conflicts: dict
    lower: dict
    upper: dict


def admissible(target, take):
    """One partly selected band, all earlier full, all later empty."""
    if not target.low <= take <= target.high:
        return False
    closed = False
    for _, band in target.bands:
        n = sum(b in take for b in band)
        if closed and n:
            return False
        if n < len(band):
            closed = True
    return True


class Layer:
    """Keep the nearest feasible ancestor. A None parent denotes the common root."""

    def __init__(self, targets, parent):
        self.targets = targets
        self.parent = parent
        self.order = list(targets)
        self.children = defaultdict(list)
        self.choices = {}
        seen = {None}
        check(set(targets) == set(parent), "parent coverage")
        for node, t in targets.items():
            p = parent[node]
            check(p in seen, ("ancestor order", node, p))
            self.children[p].append(node)
            seen.add(node)
            self.choices[node] = t.high - t.low
            bands = [b for _, band in t.bands for b in band]
            check(
                len(set(bands)) == len(bands) and set(bands) == self.choices[node],
                ("variable cover", node),
            )
        self.verify_bounds(
            {k: t.low for k, t in targets.items()},
            {k: t.high for k, t in targets.items()},
        )

    @classmethod
    def project(cls, tree, targets):
        nearest = {tree.root: None}
        parent = {}
        for node in tree.inside[1:]:
            p = nearest[tree.parent[node]]
            if node in targets:
                parent[node] = p
                nearest[node] = node
            else:
                nearest[node] = p
        return cls(targets, parent)

    def variables(self):
        for node in sorted(self.order):
            for block in sorted(self.choices[node]):
                yield node, block

    def verify_bounds(self, lower, upper):
        """Both extrema nest. Sibling minima avoid every other sibling maximum.

        Hence for any node there is a whole assignment attaining its maximum:
        give its ancestors and itself their maxima, and all others their minima.
        This explicitly includes every fixed group; the root takes all units.
        """
        for node, t in self.targets.items():
            lo, hi = lower[node], upper[node]
            check(
                lo <= hi and admissible(t, lo) and admissible(t, hi),
                ("invalid extrema", node),
            )
            p = self.parent[node]
            if p is not None:
                check(lo <= lower[p] and hi <= upper[p], ("containment", node, p))
        for p, family in self.children.items():
            used_min, used_max = set(), set()
            for node in family:
                check(
                    used_min.isdisjoint(upper[node])
                    and used_max.isdisjoint(lower[node]),
                    ("fixed sibling collision", p, node),
                )
                used_min.update(lower[node])
                used_max.update(upper[node])

    def solve(self, demands):
        """Track the origins of all propagations to enumerate contradictory pairs.

        Each inclusion adds a chain of positive implications to the baseline.
        Exclusion clashes with an inclusion that forces its variable. Inclusions
        clash if their consequences first meet in separate child subtrees.
        """
        demands = frozenset(demands)
        positive, negative = defaultdict(set), defaultdict(set)
        for k, b, act in demands:
            check(
                k in self.choices and b in self.choices[k] and act in ("in", "out"),
                ("invalid request", k, b, act),
            )
            (positive if act == "in" else negative)[k].add(b)
        conflicts = {}
        lower = {}
        pending = {}
        for k in chain(reversed(self.order), (None,)):
            forced = defaultdict(set)
            # Check all competing children, including when k already requires
            # this block. Only then may propagation stop at a fixed inclusion.
            for c in self.children[k]:
                for b, sources in pending.pop(c).items():
                    if b in forced:
                        for x, y in product(forced[b], sources):
                            check(x != y, ("single request collision", x))
                            pair = (x, y) if x < y else (y, x)
                            witness = ("siblings", k or "", b)
                            if pair not in conflicts or witness < conflicts[pair]:
                                conflicts[pair] = witness
                    forced[b].update(sources)
            if k is None:
                break
            t = self.targets[k]
            for b in t.low:
                forced.pop(b, None)
            for b in positive[k]:
                forced[b].add((k, b, "in"))
            later = set()
            for _, band in reversed(t.bands):
                # Do not feed dependencies back into peers in the same band.
                local = set()
                for b in band:
                    if later:
                        forced[b].update(later)
                    if b in forced:
                        if b in negative[k]:
                            y = (k, b, "out")
                            for x in forced[b]:
                                pair = (x, y) if x < y else (y, x)
                                conflicts[pair] = ("exclude", k, b)
                        local.update(forced[b])
                later.update(local)
            lower[k] = t.low.union(forced)
            pending[k] = forced
        check(not pending, "unconsumed child constraints")
        if conflicts:
            # No unique tree or variable bounds on an infeasible instance.
            return Outcome(demands, conflicts, {}, {})

        upper = {}
        for p in chain((None,), self.order):
            used = set().union(*(lower[c] for c in self.children[p]))
            for k in self.children[p]:
                t = self.targets[k]
                banned = negative[k] | (used - lower[k])
                if p is not None:
                    banned.update(t.high - upper[p])
                chosen = set(t.low)
                for _, band in t.bands:
                    chosen.update(b for b in band if b not in banned)
                    if not banned.isdisjoint(band):
                        break
                upper[k] = frozenset(chosen)
        self.verify_bounds(lower, upper)
        for k, b, act in demands:
            check(
                (b in lower[k]) if act == "in" else (b not in upper[k]),
                ("violated requirement", k, b, act),
            )
        return Outcome(demands, conflicts, lower, upper)

    def policies(self, flags, split_only=False):
        if not split_only:
            yield "baseline", self.solve(())
        if flags is None:
            return
        for scope in ("split",) if split_only else ("split", "all"):
            requests = flags[scope]
            full = self.solve(requests)
            yield scope, full
            suspend = set(chain.from_iterable(full.conflicts))
            partial = self.solve(requests - suspend)
            check(not partial.conflicts, ("deferred infeasible", scope))
            yield scope + "_deferred", partial
            only = self.solve(x for x in requests if x[2] == "out")
            check(not only.conflicts, ("exclusions infeasible", scope))
            yield scope + "_exclude", only
