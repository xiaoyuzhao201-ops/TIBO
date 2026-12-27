"""Exhaustive check of the insertion cells against literal cluster compatibility."""
from itertools import product
from unittest import TestCase
from tibo.systematics.placement import Placement, Cells, membership
from tibo.systematics.tree import Index


def partitions(names):
    if not names:
        yield ()
        return
    for blocks in partitions(names[1:]):
        yield ((names[0],),) + blocks
        for i, b in enumerate(blocks):
            yield blocks[:i] + ((names[0],) + b,) + blocks[i+1:]


def trees(names):
    if len(names) == 1:
        yield names[0]
    else:
        for parts in partitions(names):
            if len(parts) >= 2:
                yield from product(*(trees(part) for part in parts))


def index(tree):
    def emit(node, parent, k):
        tip = isinstance(node, str)
        yield dict(id=k, parent=parent, sample=node if tip else "")
        if not tip:
            for i, sub in enumerate(node):
                yield from emit(sub, k, k + str(i))
    return Index(emit(tree, "", "n"))


def compatible(a, b):
    return all(not (s & t and s-t and t-s) for s in a for t in b)


def visible(tree, omit, placement=None):
    # A hypothetical extra leaf enters under a fork or above the designated node.
    clusters = []
    for k in tree.pre:
        group = set(tree.descendants(k)) - set(omit)
        if placement:
            kind, kx = placement
            if k == kx and kind != "fork":
                clusters.append(group | {"x"})
            elif k in tree.path(kx):
                group.add("x")
        if group:
            clusters.append(group)
    return clusters


def enumerate_sites(target, source, pairing, omitted):
    cells = Cells(target)
    expected = set()
    for label in cells.labels:
        if compatible(visible(target, omitted, label), visible(source, "y")):
            expected.add(label)
    calculated, mask = Placement(cells, source, pairing).locate("x")
    actual = {cell for i,cell in enumerate(cells.labels) if mask & (1 << i)}
    return expected, actual, calculated


class Insertion(TestCase):
    def test_all_binary_and_unresolved_four_tip_trees(self):
        left = [index(t) for t in trees("abct")]
        right = [index(t) for t in trees("abcx")]
        self.assertEqual((len(left),len(right)),(26,26))
        checked = 0
        for target, source in product(left, right):
            if not compatible(visible(target, "t"), visible(source, "x")):
                continue
            expected, actual, row = enumerate_sites(target, source, {s:s for s in "abc"}, "t")
            self.assertEqual(actual, expected)
            self.assertEqual(row["edges"] + row["forks"] + row["stem"],len(actual))
            self.assertEqual(bool(row["unique_cell"]), len(actual) == 1)
            for k, required, optional, outside in membership(target,[row]):
                inside = [k in target.path(v) and (v != k or mode == "fork") for mode,v in expected]
                self.assertEqual((required, optional, outside),
                                 (int(all(inside)),int(any(inside) and not all(inside)),int(not any(inside))))
            checked += 1
        self.assertEqual(checked,382)

    def test_wholly_unpaired_subtree_and_multiple_hidden_ancestors(self):
        target = index((((("a","b"),"d"),("e","f")),("c","g")))
        source = index(((("a","b"),("x","y")),"c"))
        expected, actual, row = enumerate_sites(target, source, {s:s for s in "abc"}, "defg")
        self.assertEqual(expected, actual)
        self.assertEqual(row["nearby"],2)
        self.assertEqual(row["stem"],0)

    def test_not_enough_context(self):
        target = index(("a","b"))
        with self.assertRaisesRegex(ValueError,"too few anchors"):
            Placement(Cells(target),index(("a","x")),{"a":"a"})
        with self.assertRaisesRegex(ValueError,"already paired"):
            Placement(Cells(target),target,{"a":"a","b":"b"}).locate("a")
