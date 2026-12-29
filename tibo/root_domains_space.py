"""G52. Conditional spaces of labeled leaf positions under exact root memberships.

Root choices are enumerated by the G28 stage order. Given an exact root we
specialize a solved implication graph instead of solving its full exterior
once per subset. Every local product is checked against the original graph.
"""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import prod

from .boundary_input import FOCUS
from .systematics import ensure


def choices(stages):
    """A prefix of whole stages and one nonempty subset, including the empty baseline once."""
    earlier = frozenset()
    yield earlier
    for stage in stages:
        ordered = sorted(stage)
        for n in range(1, len(ordered) + 1):
            for subset in combinations(ordered, n):
                yield earlier.union(subset)
        earlier = earlier.union(ordered)


@dataclass
class Placement:
    extra: frozenset
    locations: dict
    outside: frozenset

    @property
    def total(self):
        return prod(map(len, self.locations.values()))

    @property
    def projected(self):
        return {b: v for b, v in self.locations.items() if b not in self.extra}

    @property
    def extensions(self):
        return prod(len(self.locations[b]) for b in self.extra)


class Frame:
    """The same fixed G10 anchors and projected targets for every panel in one layer."""

    def __init__(self, frame):
        self.frame = frame
        self.d = d = frame.d
        self.parent = parent = {FOCUS: ""}
        for n, p in frame.parent.items():
            if p in parent:
                parent[n] = p
        self.path = {"": frozenset()}
        for n, p in parent.items():
            self.path[n] = self.path[p] | {n}
        self.anchors = anchors = d.core(FOCUS)
        self.root = frame.nodes[FOCUS]
        self.core = frozenset(d.block[u] for u in self.root.low)
        ensure(
            len(anchors) == 301
            and len(self.core) == 48
            and len(self.root.low) == 61
            and set().union(*(d.blocks[b] for b in self.core)) == self.root.low,
            "G29 block coverage",
        )
        self.interior = frozenset(i for k in parent for i in frame.indices[k])
        self.root_ids = frozenset(frame.indices[FOCUS])
        self.local = self.interior - self.root_ids
        self.fixed = defaultdict(list)
        for k in parent:
            c = frame.nodes[k]
            ensure(
                c.low <= self.root.low and c.high <= self.root.high, "members outside projection"
            )
            for b in {d.block[u] for u in c.low}:
                ensure(d.blocks[b] <= c.low, "partly included block")
                self.fixed[b].append(k)
        self.anchors_at = {
            u: next(n for n in reversed(d.tree.path(d.tree.leaf[d.anchor[u]])) if n in parent)
            for u in sorted(anchors)
        }

    def units(self, extra):
        return self.anchors | self.root.low | frozenset(u for b in extra for u in self.d.blocks[b])

    def identity(self, extra):
        return self.d.group(self.units(extra))


class Conditional:
    """Compile the previous global solution for repeated restrictions to one focal subtree."""

    def __init__(self, geometry, base):
        self.g = g = geometry
        self.frame = frame = g.frame
        self.base = base
        ensure(base.feasible, "inconsistent full-layer requirements")
        a, b, self.ways = frame.bounds(FOCUS, base)
        ensure(a == g.root.low, "core differs from G42")
        self.extra = frozenset(g.d.block[u] for u in b - a)
        self.free = g.root_ids - base.yes - base.no
        ensure(self.free == {frame.id[FOCUS, t] for t in self.extra}, "recovered root options")
        self.stages = tuple(stage & self.extra for stage in g.root.bands)
        self.local = tuple(sorted(g.local - base.yes - base.no))
        # Parent order is inherited from the full graph. The fixed nodes of
        # each block must be one path and this path does not change when a
        # root bit is switched on: implications only go upwards or to an
        # earlier stage of the same node.
        yes = defaultdict(set)
        for b, path in g.fixed.items():
            yes[b].update(path)
        for i in g.interior & base.yes:
            k, t = frame.key[i]
            yes[t].add(k)
        self.top = {}
        for t, places in yes.items():
            deepest = max(places, key=lambda n: len(g.path[n]))
            ensure(g.path[deepest] == places, "mandatory positions do not nest")
            self.top[t] = deepest
        ensure(self.top.keys() == g.core, "unexpected mandatory root choice")
        self.on = {b: frame.closure.implied[frame.id[FOCUS, b]] - base.yes for b in self.extra}
        self.exclusions = {
            b: frozenset(j for i in v for j in frame.closure.mutex.get(i, ()) if j != i)
            for b, v in self.on.items()
        }

    def specialize(self, extra):
        g = self.g
        frame = self.frame
        graph = frame.closure
        added = frozenset().union(*(self.on[b] for b in extra))
        selected = {frame.id[FOCUS, b] for b in extra}
        forbidden = (self.free - selected).union(*(self.exclusions[b] for b in extra))
        ensure(
            added & g.interior == selected
            and added.isdisjoint(self.base.no)
            and forbidden.isdisjoint(added)
            and forbidden.isdisjoint(self.base.yes),
            "chosen root cannot extend to the whole layer",
        )
        # Explicitly enumerate all local atoms which can still be made true.
        # A free variable is impossible exactly when its transitive positive
        # prerequisites encounter a new exclusion. All former exclusions were
        # already tested by the whole-layer solver.
        available = {i for i in self.local if graph.implied[i].isdisjoint(forbidden)}
        owners = {**{b: {k} for b, k in self.top.items()}, **{b: {FOCUS} for b in extra}}
        for i in available:
            node, block = frame.key[i]
            ensure(block in owners, "optional unit not present in the chosen root")
            owners[block].add(node)
            for j in graph.edges[i]:
                if j not in self.base.yes and j not in added:
                    ensure(
                        j in available and frame.key[j] == (g.parent[node], block),
                        "coupled stages or an external prerequisite",
                    )
            for j in graph.mutex.get(i, ()):
                if j in available:
                    k, t = frame.key[j]
                    ensure(
                        t == block and g.parent[k] == g.parent[node], "cross-block incompatibility"
                    )
        for b, places in owners.items():
            top = self.top.get(b, FOCUS)
            ensure(all(k == top or g.parent[k] in places for k in places), "gap in the owner path")
        return Placement(extra, {b: frozenset(v) for b, v in owners.items()}, added - g.interior)

    def enumerate(self):
        count = 0
        for extra in choices(self.stages):
            yield self.specialize(extra)
            count += 1
        ensure(count == self.ways, "root domain cardinality")
