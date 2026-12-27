"""Exhaustive small-tree checks of endpoint masking, never using study names."""
from itertools import combinations
import unittest

from tools.audit_influence import binary_distances, conflicts, minimum, singles, testable


def masks(points):
    for n in range(len(points)+1):
        for selected in combinations(sorted(points),n):
            yield frozenset(selected)


def trees(points):
    """All unordered rooted binary trees as families of clusters, including root and tips."""
    if len(points) == 1:
        yield frozenset([points])
        return
    for part in masks(points):
        if min(points) not in part or part == points:
            continue
        for a in trees(part):
            for b in trees(points-part):
                yield a | b | {points}


class TestInfluence(unittest.TestCase):
    def exhaustive(self, query, sources):
        # Independent oracle: literally project every tree onto the surviving tips.
        # In a binary tree the target must appear, be the root, be a tip, or be empty.
        points = frozenset().union(*(u for u,_ in sources))
        opposed = [(u,t) for u,t in sources if query & u and query & u not in t]
        if not opposed:
            return False
        checks = [(query & u,u-query) for u,_ in opposed]
        clauses = [parts for u,t in sources for parts in conflicts(query & u,t)]
        feasible, informative = [], []
        for dropped in masks(points):
            if any((query & u)-dropped not in ({g-dropped for g in t} | {frozenset()})
                   for u,t in sources):
                continue
            feasible.append(dropped)
            if all(1 < len((query & u)-dropped) < len(u-dropped) for u,_ in opposed):
                informative.append(dropped)
        self.assertEqual(singles(clauses), {next(iter(d)) for d in feasible if len(d)==1})
        self.assertEqual({x for x in singles(clauses) if testable({x},checks)},
                         {next(iter(d)) for d in informative if len(d)==1})
        for found, choices in ((minimum(clauses),feasible),(minimum(clauses,checks),informative)):
            if choices:
                self.assertIn(found, choices)
                self.assertEqual(len(found), len(choices[0]))
            else:
                self.assertIsNone(found)
        if len(opposed)==1:
            u,t = opposed[0]
            self.assertEqual(binary_distances(query & u,u,t),
                             (len(feasible[0]), len(informative[0]) if informative else None))
        return True

    def test_all_five_tip_trees_and_queries(self):
        u = frozenset(range(5))
        all_trees = list(trees(u))
        self.assertEqual(len(all_trees),105)
        checked = sum(self.exhaustive(x,[(u,t)]) for t in all_trees for x in masks(u))
        self.assertEqual(checked,105*22)

    def test_joint_mask_different_overlap_and_opponents(self):
        a,b = frozenset(range(4)),frozenset(range(1,5))
        for ta in trees(a):
            for tb in trees(b):
                self.exhaustive(frozenset([0,1,2]),[(a,ta),(b,tb)])

    def test_first_example_can_mislead(self):
        x = frozenset("ab")
        groups = [frozenset("ac"),frozenset("bd")]
        all_parts = list(conflicts(x,groups))
        self.assertEqual(singles(all_parts[:1]),set("abc"))
        self.assertEqual(singles(all_parts),set("ab"))
        self.assertEqual(minimum(all_parts,[(x,frozenset("cde"))]),frozenset("cd"))
        self.assertIsNone(minimum(all_parts,[(x,frozenset("cd"))]))
