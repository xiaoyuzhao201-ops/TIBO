"""A single exceptional terminal below a wholly zero immediate root child."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import prod

from study.g40.constraints.history import check
from study.g42.independent.positions import reduction
from study.g42.independent.scores import data, frontier

from .replay import BLOCK, UNIT, Insert

BRANCH = "i10-n00236"


def add(table, key, n, witness):
    if key in table:
        old, previous = table[key]
        table[key] = (old + n, previous)
    else:
        table[key] = (n, witness)


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


@cache
def inserted(front, k):
    """At root 0 add (1,0). At root 1 replace (0,1) by (0,k) or (1,1)."""
    zero, one = front
    check(k > 0 and all(loss for _, loss in one), "missing reference observation")
    return (
        tuple((g + 1, loss) for g, loss in zero),
        frontier(
            point for g, loss in one for point in ((g, loss + k - 1), (g + 1, loss))
        ),
    )


class Region:
    def __init__(self, shape, obs, branch=BRANCH, unit=UNIT, block=BLOCK):
        check(shape.blocks[block] == (unit,) and unit not in obs, "focal record")
        check(shape.parent[branch] == shape.nodes[0], "root edge")
        self.shape = shape
        self.owners = shape.choices[block]
        self.block = block
        chains = {branch: {branch}}
        children = defaultdict(set)
        for k, p in shape.parent.items():
            if p in chains:
                chains[k] = chains[p] | {k}
                children[p].add(k)
        self.desc = set(chains)
        check(set(self.owners) <= self.desc, "position beyond focal branch")
        relevant = [chains[o] for o in self.owners]
        direct = {
            node: tuple(int(node in path) for path in relevant) for node in chains
        }
        # An off-path child pays one loss when any observed zero occurs
        # anywhere under it. Several zeros in that same component count once.
        bits = {k: 1 << i for i, k in enumerate(chains)}
        self.sides = tuple(
            sum(bits[c] for k in path for c in children[k] - path) for path in relevant
        )
        keep = 0
        for m in self.sides:
            keep |= m
        touched = {k: sum(bits[c] for c in path) & keep for k, path in chains.items()}
        anchors = [p for x, p in shape.anchors.items() if p in chains and x in obs]
        check(
            anchors
            and all(
                obs[x] == 0
                for x, p in shape.anchors.items()
                if p in chains and x in obs
            ),
            "branch contains nonzero anchors or no fixed zero",
        )
        initial = (0,) * len(self.owners)
        mandatory = 0
        for p in anchors:
            initial = plus(initial, direct[p])
            mandatory |= touched[p]
        groups, states = reduction(shape, obs)
        groups.pop(block)
        states.pop(block)
        self.fixed = data(shape, obs, states)
        self.states = states
        self.inside = {}
        self.both = []
        self.outside = {}
        for b, reduced in sorted(groups.items()):
            allowed = shape.choices[b]
            options = [p for p in allowed if p in chains]
            if not states[b] or not options:
                self.outside[b] = reduced
                continue
            check(set(states[b]) == {0}, "branch admits another positive terminal")
            self.inside[b] = options
            beyond = [p for p in allowed if p not in chains]
            if beyond:
                self.both.append(b)
                self.outside[b] = [(p, 1) for p in beyond] + [(None, 1)]
            else:
                common = keep
                for p in options:
                    common &= touched[p]
                mandatory |= common
        self.constant = initial, mandatory
        self.features = {}
        for b, options in self.inside.items():
            effects = {}
            for p in options:
                values = tuple(len(states[b]) * n for n in direct[p])
                add(effects, (values, touched[p] & ~mandatory), 1, p)
            self.features[b] = effects

    def active(self, mask):
        return sorted(
            (self.inside.keys() - set(self.both))
            | {b for i, b in enumerate(self.both) if mask >> i & 1}
        )

    def paths(self, mask):
        active = self.active(mask)
        distribution = {self.constant: (1, ())}
        for b in active:
            new = {}
            for (x, hit), (count, path) in distribution.items():
                for (y, plus_hit), (n, p) in self.features[b].items():
                    add(new, (plus(x, y), hit | plus_hit), count * n, (*path, p))
            distribution = new
        answer = {}
        for (v, occupied), (weight, path) in distribution.items():
            k = tuple(
                a + (occupied & sides).bit_count()
                for a, sides in zip(v, self.sides, strict=True)
            )
            add(answer, k, weight, path)
        check(
            sum(n for n, path in answer.values())
            == prod(len(self.inside[b]) for b in active),
            "path multiplicity",
        )
        return answer

    def basis(self):
        groups = {}
        for selected in product(*self.outside.values()):
            points = {
                b: k for b, (k, _) in zip(self.outside, selected, strict=True) if k
            }
            mask = sum(1 << i for i, b in enumerate(self.both) if b not in points)
            weight = prod(w for _, w in selected)
            for b in self.active(mask):
                points[b] = self.inside[b][0]
            gate = self.place(points)
            add(groups, (mask, gate.scores[gate.root]), weight, points)
        return groups

    def place(self, points):
        return Insert(
            self.shape, self.fixed, ((p, self.states[b]) for b, p in points.items())
        )
