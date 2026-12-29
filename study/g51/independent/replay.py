"""G51. Hold all other locations fixed and insert the focal leaf on each path."""

from collections import defaultdict
from functools import cache

from study.g40.constraints.history import check
from study.g42.independent.scores import message, render

RECORD = "tbm002004"
UNIT = "tbubbdab3d5f01568cf441b"
BLOCK = "b49855e3ed099d2c17476"
LABELS = {"unknown": None, "zero": 0, "one": 1}
TREATMENTS = ("native", "submerged")


@cache
def describe(front):
    return render(front[0]), render(front[1])


class Insert:
    """Start from a fixed tree without the focal observation. Update its path."""

    def __init__(self, shape, counts, leaves):
        self.parent = shape.parent
        self.root = shape.nodes[0]
        self.children = defaultdict(list)
        for k in shape.nodes:
            self.children[self.parent[k]].append(k)
        terminal = {k: [counts[k][0], counts[k][1]] for k in shape.nodes}
        for k, states in leaves:
            for s in states:
                terminal[k][s] += 1
        self.terminal = terminal
        self.scores = {}
        for k in reversed(shape.nodes):
            self.scores[k] = message(
                *terminal[k], tuple(self.scores[c] for c in self.children[k])
            )

    def at(self, owner, state):
        initial = self.scores[self.root]
        if state is None:
            return initial
        check(state in (0, 1), "invalid label")
        k, previous, new = owner, None, None
        while k:
            z, o = self.terminal[k]
            if k == owner:
                z += int(state == 0)
                o += int(state == 1)
            children = tuple(
                new if c == previous else self.scores[c] for c in self.children[k]
            )
            new = message(z, o, children)
            if new == self.scores[k]:
                return initial
            k, previous = self.parent[k], k
        return new


def decode(options, layout, owner, block=BLOCK):
    others = sorted(options.keys() - {block})
    data = bytes.fromhex(layout)
    check(len(data) == len(others) and owner in options[block], "invalid assignment")
    result = {block: owner}
    for b, n in zip(others, data):
        check(n < len(options[b]), "unavailable position")
        result[b] = options[b][n]
    return result


def graph(shape, assignment):
    check(assignment.keys() == shape.blocks.keys(), "incomplete placement")
    parent = {k: p or "" for k, p in shape.parent.items()}
    parent.update(shape.anchors)
    for b, members in shape.blocks.items():
        p = assignment[b]
        check(p in shape.choices[b], "illegal location")
        for x in members:
            check(x not in parent, "duplicate leaf")
            parent[x] = p
    return parent


def newick(parent):
    children = defaultdict(list)
    for k, p in parent.items():
        children[p].append(k)
    (root,) = children[""]
    seen = set()

    def visit(k):
        check(k not in seen, "duplicate node")
        seen.add(k)
        if not children[k]:
            return k
        check(len(children[k]) > 1, "unary branch")
        return "(" + ",".join(visit(c) for c in sorted(children[k])) + ")" + k

    tree = visit(root) + ";"
    check(seen == parent.keys(), "disconnected tree")
    return tree
