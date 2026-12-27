"""Prune already-published numerical trees and test an unrooted quartet by four-point sums."""

import re
from decimal import Decimal

from .systematics import ensure

NUMBER = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")
LABEL = re.compile(r"[^\s:(),;\[\]'\"]+")
NUMERIC = re.compile(rb"[()]|[0-9]+")


def fork(children):
    if not children:
        return None
    if len(children) == 1:
        return children[0]
    return tuple(children)


def integers(raw, labels=None):
    """Stream a verified numerical Newick, retaining only the requested leaves."""
    if raw == b".":
        return None
    stack = [[]]
    for token in NUMERIC.findall(raw):
        if token == b"(":
            stack.append([])
            continue
        if token == b")":
            ensure(len(stack) > 1, "unbalanced numeric tree")
            node = fork(stack.pop())
        else:
            node = int(token) if labels is None else labels.get(token)
        if node is not None:
            stack[-1].append(node)
    ensure(len(stack) == 1 and len(stack[0]) <= 1 and raw.endswith(b";"), "incomplete numeric tree")
    return fork(stack[0])


def encode(t):
    if t is None:
        return "."

    def to_text(node):
        if isinstance(node, int):
            return str(node)
        return "(" + ",".join(map(to_text, node)) + ")"

    return to_text(t) + ";"


def leaves(tree):
    if tree is None:
        return frozenset()
    if isinstance(tree, int):
        return frozenset([tree])
    result = set()
    for node in tree:
        part = leaves(node)
        ensure(result.isdisjoint(part), "repeated material")
        result.update(part)
    return frozenset(result)


def parse_published(raw):
    """Strict parser for simple terminal tokens, optional support and branch lengths.

    Lengths are consumed but never used. An annotation on the Newick root is
    kept separate, as it has no incoming branch that could be contracted.
    """
    s = raw.strip()
    position = 0
    seen = set()
    supports = []

    ensure(s.endswith(";") and s.startswith("("), "expected one terminated published tree")

    def number():
        nonlocal position
        m = NUMBER.match(s, position)
        if m:
            position = m.end()
            return Decimal(m[0])
        return None

    def read(is_root=False):
        nonlocal position
        ensure(position < len(s), "missing terminal")
        if s[position] == "(":
            position += 1
            children = [read()]
            while s[position] == ",":
                position += 1
                children.append(read())
            ensure(s[position] == ")" and len(children) > 1, "malformed internal node")
            position += 1
            support = number()
            if not is_root:
                supports.append(support)
            node = tuple(children), support
        else:
            m = LABEL.match(s, position)
            ensure(m and m[0] not in seen, "duplicate or missing tip")
            node = m[0]
            seen.add(node)
            position = m.end()
        if s[position] == ":":
            position += 1
            ensure(number() is not None, "missing branch length")
        return node

    tree = read(True)
    ensure(s[position:] == ";" and not isinstance(tree, str), "incomplete tree")
    return tree, seen, supports


def prune(tree, labels, threshold=None):
    """First decide which *original* internal edges to keep, then project."""

    def visit(t, root=False):
        if isinstance(t, str):
            return [labels[t]] if t in labels else []
        children, support = t
        below = []
        for child in children:
            below.extend(visit(child))
        if not root and threshold is not None:
            ensure(support is not None, "no bootstrap support supplied")
            if support < threshold:
                return below
        return [fork(below)] if below else []

    return fork(visit(tree, True))


def distances(tree):
    """Use unit edge lengths. Equality among the three sums preserves a polytomy."""
    matrix = {}

    def visit(node, depth):
        if isinstance(node, int):
            ensure(node not in matrix, "aliased terminal")
            matrix[node] = {node: 0}
            return [(node, depth)]
        left = []
        for child in node:
            right = visit(child, depth + 1)
            for i, a in left:
                for j, b in right:
                    matrix[i][j] = matrix[j][i] = a + b - 2 * depth
            left.extend(right)
        return left

    if tree is not None:
        visit(tree, 0)
    return matrix


def direction(d, x, z, y, o):
    a = d[x][z] + d[y][o]
    b = d[x][y] + d[z][o]
    c = d[x][o] + d[z][y]
    if a == b == c:
        return 3
    if a < b == c:
        return 0
    if b < a == c:
        return 1
    if c < a == b:
        return 2
    raise ValueError("not a tree metric")
