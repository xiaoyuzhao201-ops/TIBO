"""G62. Given one binary tree, recover every placement admitting it.

An internal node has a unique set of anchored descendants in the fixed
backbone. In the binary tree a whole chain may display that same set.
For each domain box count the allowed cuts on each chain separately.
"""

from collections import defaultdict
from math import prod

from .quartet_rows import parse_published
from .resolution_unique import paths
from .resolution_witness import check_refinement, newick
from .systematics import ensure


def parse(text):
    value, seen, supports = parse_published(text)

    def branch(t):
        if isinstance(t, str):
            return t
        a, b = t[0]
        return branch(a), branch(b)

    tree = branch(value)
    ensure(newick(tree) + ";" == text, "expected an unannotated binary tree")
    return tree


class Inverse:
    def __init__(self, parts):
        self.parts = parts
        s = parts[0]
        self.units = s.check()
        self.ids = {u: 1 << i for i, u in enumerate(sorted(self.units))}
        self.bundles = {b: sum(self.ids[u] for u in group) for b, group in s.blocks.items()}
        self.reference = sum(self.ids[u] for u in s.anchors)
        self.core = defaultdict(int)
        ancestors = paths(s)
        self.ancestors = ancestors
        for u, n in s.anchors.items():
            for a in ancestors[n]:
                self.core[a] |= self.ids[u]
        self.index = {v: n for n, v in self.core.items()}
        ensure(len(self.index) == len(s.parent) and 0 not in self.index, "ambiguous anchor groups")
        self.bounds = []
        for box in parts:
            ensure(
                box.parent == s.parent and box.anchors == s.anchors and box.blocks == s.blocks,
                "different backbone",
            )
            bounds = {}
            for n in s.parent:
                lower = upper = self.core[n]
                for b, domain in box.options.items():
                    if n in ancestors[domain[0]]:
                        lower |= self.bundles[b]
                        upper |= self.bundles[b]
                    elif n in domain:
                        upper |= self.bundles[b]
                bounds[n] = lower, upper
            self.bounds.append(bounds)

    def groups(self, tree):
        out = defaultdict(list)

        def visit(t):
            if isinstance(t, str):
                return self.ids[t]
            a, b = t
            x, y = visit(a), visit(b)
            ensure(not x & y, "duplicate leaf")
            both = x | y
            n = self.index.get(both & self.reference)
            if n and all(both & z in (0, z) for z in self.bundles.values()):
                out[n].append(both)
            return both

        ensure(visit(tree) == sum(self.ids.values()), "incomplete tree")
        return out

    def recover(self, tree):
        """Return placement multiplicity and the globally shallowest representing assignment.

        Adjacent chains cannot interleave: the anchor sets force inclusion
        in the right direction. Distinct sibling chains cannot overlap.
        Positions along every original path therefore recover one block
        owner, and the lower and upper sets impose precisely its domain.
        """
        groups = self.groups(tree)
        smallest = {}
        counts = []
        for bounds in self.bounds:
            accepted = {
                n: [z for z in groups[n] if z & lo == lo and z & hi == z]
                for n, (lo, hi) in bounds.items()
            }
            size = prod(len(v) for v in accepted.values())
            counts.append(size)
            if size:
                for n, v in accepted.items():
                    smallest[n] = min(v[0], smallest.get(n, v[0]))
        ensure(0 < sum(counts) <= sum(s.count for s in self.parts), "tree has no valid placement")
        owners = {}
        for n in self.parts[0].parent:
            for b, z in self.bundles.items():
                if z & smallest[n]:
                    ensure(
                        b not in owners or owners[b] in self.ancestors[n],
                        "overlap of incomparable nodes",
                    )
                    owners[b] = n
        valid = [
            i
            for i, box in enumerate(self.parts)
            if all(n in box.options[b] for b, n in owners.items())
        ]
        ensure(len(valid) == 1 and counts[valid[0]], "no unique minimum or overlapping boxes")
        backbone = self.parts[valid[0]].realize(owners)
        check_refinement(tree, backbone)
        ensure(
            all(
                sum(self.ids[u] for u in backbone.descendants(n)) == z for n, z in smallest.items()
            ),
            "inconsistent minimum",
        )
        return sum(counts), valid[0], owners
