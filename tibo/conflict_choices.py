"""G44. Maximal compatible subsets of the hard membership requests.

Only vertices incident to a conflict need a choice. An integer bit represents
one tuple of maximal independent sets, one choice per conflict component.
"""

from collections import defaultdict
from dataclasses import dataclass
from math import prod

from study.g40.constraints.history import check

MAXIMAL = "maximal"
MAXIMUM = "maximum"
FAMILIES = MAXIMAL, MAXIMUM


def label(request):
    return "/".join(request)


def names(requests):
    return ",".join(sorted(map(label, requests)))


def maximal(vertices, neighbors):
    """Pivoting Bron–Kerbosch on compatibility, keeping original vertex keys."""
    free = frozenset(vertices)
    compatible = {x: free - {x} - neighbors[x] for x in free}

    def visit(chosen, pending, excluded):
        if not pending and not excluded:
            yield chosen
            return
        pivot = min(
            pending | excluded, key=lambda x: (-len(compatible[x] & pending), x)
        )
        for x in sorted(pending - compatible[pivot]):
            yield from visit(
                chosen | {x}, pending & compatible[x], excluded & compatible[x]
            )
            pending = pending - {x}
            excluded = excluded | {x}

    yield from visit(frozenset(), free, frozenset())


@dataclass(frozen=True)
class Component:
    vertices: frozenset
    choices: tuple

    @property
    def largest(self):
        return max(map(len, self.choices))

    def selected(self, family):
        check(family in FAMILIES, "unknown G44 family")
        bound = self.largest if family == MAXIMUM else 0
        return tuple(s for s in self.choices if len(s) >= bound)


class Partition:
    def __init__(self, demands, pairs):
        self.demands = frozenset(demands)
        self.neighbors = defaultdict(set)
        for a, b in pairs:
            check(a != b and {a, b} <= self.demands, ("malformed conflict", a, b))
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        self.fixed = self.demands - self.neighbors.keys()
        self.parts = []
        pending = set(self.neighbors)
        while pending:
            component = set()
            stack = {min(pending)}
            while stack:
                x = stack.pop()
                component.add(x)
                stack.update(self.neighbors[x] - component)
            pending -= component
            choices = tuple(
                sorted(
                    maximal(component, self.neighbors),
                    key=lambda s: names(component - s),
                )
            )
            check(
                choices and len(choices) == len(set(choices)),
                "missing or repeated subset",
            )
            for keep in choices:
                check(
                    all(self.neighbors[x].isdisjoint(keep) for x in keep),
                    "adjacent pair retained",
                )
                check(
                    all(self.neighbors[x] & keep for x in component - keep),
                    "nonmaximal choice",
                )
            check(set().union(*choices) == component, "omitted vertex")
            self.parts.append(Component(frozenset(component), choices))


def repeated(mask, width, n):
    """Replicate a width-bit integer n times by shifts and doubling."""
    out = 0
    while n:
        if n & 1:
            out = (out << width) | mask
        n >>= 1
        if n:
            mask |= mask << width
            width *= 2
    return out


class Plans:
    """Cartesian products in lexicographic order, with little-endian bit indices."""

    def __init__(self, partition, family):
        self.family = family
        self.graph = partition
        self.options = [p.selected(family) for p in partition.parts]
        self.widths = tuple(map(len, self.options))
        self.n = prod(self.widths)
        self.all = (1 << self.n) - 1
        self.includes = {}
        self.masks = []
        for i, choices in enumerate(self.options):
            stride = prod(self.widths[i + 1 :])
            width = stride * len(choices)
            start = repeated((1 << stride) - 1, stride * len(choices), self.n // width)
            local = {s: start << (j * stride) for j, s in enumerate(choices)}
            check(sum(local.values()) == self.all, "missing plans")
            for x in partition.parts[i].vertices:
                self.includes[x] = sum(bit for s, bit in local.items() if x in s)
            self.masks.append(local)
        self.low = len(partition.fixed) + sum(min(map(len, v)) for v in self.options)
        self.high = len(partition.fixed) + sum(max(map(len, v)) for v in self.options)
        if family == MAXIMUM:
            check(self.low == self.high, "inconsistent maximum")

    def chosen(self, index):
        check(0 <= index < self.n, ("plan index", index))
        result = []
        for choices in reversed(self.options):
            index, j = divmod(index, len(choices))
            result.append(choices[j])
        return tuple(reversed(result))

    def dropped(self, index):
        return frozenset(
            x
            for part, s in zip(self.graph.parts, self.chosen(index))
            for x in part.vertices - s
        )

    def kept(self, index):
        return self.graph.demands - self.dropped(index)


def add(bits, mask):
    """Add one to the per-plan counts in the selected positions."""
    i = 0
    while mask:
        if i == len(bits):
            bits.append(mask)
            return
        bits[i], mask = bits[i] ^ mask, bits[i] & mask
        i += 1


def histogram(bits, full):
    """Return value -> exact bit set of plans attaining this value."""
    found = {0: full}
    for i, selected in enumerate(bits):
        next_masks = {}
        for value, subset in found.items():
            if subset & selected:
                next_masks[value + (1 << i)] = subset & selected
            if subset & ~selected:
                next_masks[value] = subset & ~selected
        found = next_masks
    check(sum(found.values()) == full, "incomplete count histogram")
    return found
