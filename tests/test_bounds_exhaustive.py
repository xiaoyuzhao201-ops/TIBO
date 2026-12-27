"""Finite checks of MRCA descendant bounds using abstract rooted trees."""
from functools import cache
from itertools import combinations
import unittest

from tests.test_common_exhaustive import Oracle, families, resolution, restrict, source
from tibo.systematics.bounds import bounds
from tibo.systematics.common import Profile
from tibo.systematics.tree import Index


def targets(labels):
    return {"".join(x): frozenset(x) for n in range(1, len(labels) + 1)
            for x in combinations(labels, n)}


def constraints(oracle):
    return [t for trio in oracle.trios for t in families(trio) if len(t) == 5]


def solution_classes(oracle):
    """Keep one input list per nonempty intersection of triplet solution sets."""
    star = min(oracle.all, key=len)
    representatives = {frozenset(range(len(oracle.all))): (star,)}
    for triple in constraints(oracle):
        displayed = oracle.solutions([triple])
        for feasible, inputs in tuple(representatives.items()):
            smaller = feasible & displayed
            if smaller:
                representatives.setdefault(smaller, inputs + (triple,))
    return representatives


def outcomes(allowed, target):
    """MRCA descendants are the smallest clade containing every target label."""
    return {min((c for c in family if c >= target), key=len) for family in allowed}


@cache
def triples(family):
    result = set()
    for trio in combinations(max(family, key=len), 3):
        pair = resolution(family, trio)
        if pair:
            outside, = set(trio) - pair
            result.add((pair, outside))
    return result


def fixed_point(labels, asserted, target):
    """Literal graph flooding from the targets using only explicit triples."""
    active = frozenset(labels)
    while True:
        reached = set(target)
        size = 0
        while len(reached) != size:
            size = len(reached)
            for pair, outside in asserted:
                if outside in active and pair <= active and pair & reached:
                    reached.update(pair)
        if reached == active:
            return active
        active = frozenset(reached)


def possible(labels, forced, target):
    return target.union(y for y in labels if y not in target and
                        any((frozenset(pair), y) not in forced for pair in combinations(target, 2)))


class BoundChecks(unittest.TestCase):
    def setUp(self):
        self.profiles = self.queries = self.variable = self.unattainable = 0

    def check_profile(self, oracle, inputs):
        allowed = [oracle.all[i] for i in oracle.solutions(inputs)]
        if not allowed:
            return
        self.profiles += 1
        asserted = set.union(*(triples(t) for t in inputs))
        forced = set.intersection(*(triples(t) for t in allowed))
        profile = Profile({str(i): source(t) for i, t in enumerate(inputs)})
        witness = Index(profile.build())
        batch = targets(oracle.labels)
        answer = bounds(profile, witness, batch.copy())
        self.assertEqual(answer.keys(), batch.keys())
        for name, target in batch.items():
            values = outcomes(allowed, target)
            lower, upper = frozenset.intersection(*values), frozenset.union(*values)
            self.assertIn(lower, values)
            self.assertEqual(fixed_point(oracle.labels, asserted, target), lower)
            self.assertEqual(possible(oracle.labels, forced, target), upper)
            self.assertEqual(answer[name], (lower, upper), (inputs, target, values))
            self.assertTrue(all(isinstance(x, frozenset) for x in answer[name]))
            self.queries += 1
            self.variable += lower != upper
            self.unattainable += upper not in values

    def test_all_subsets_of_triples_through_four_labels(self):
        for n in range(1, 5):
            oracle = Oracle("abcd"[:n])
            star = min(oracle.all, key=len)
            pool = constraints(oracle)
            for mask in range(1 << len(pool)):
                inputs = [star] + [t for i, t in enumerate(pool) if mask & (1 << i)]
                self.check_profile(oracle, inputs)
        self.assertEqual((self.profiles, self.queries, self.variable, self.unattainable),
                         (140, 2042, 199, 0))

    def test_all_five_label_solution_classes(self):
        oracle = Oracle("abcde")
        for feasible, inputs in solution_classes(oracle).items():
            self.assertEqual(oracle.solutions(inputs), feasible)
            self.check_profile(oracle, inputs)
        self.assertEqual((self.profiles, self.queries, self.variable, self.unattainable),
                         (856, 26536, 12210, 180))

    def test_six_label_overlaps(self):
        oracle = Oracle("abcdef")
        domains = list(map(frozenset, ("abcd", "abef", "cdef", "bcde")))
        for i in range(0, len(oracle.all), 17):
            self.check_profile(oracle, [restrict(oracle.all[i], d) for d in domains])
        self.assertEqual((self.profiles, self.queries, self.variable, self.unattainable),
                         (162, 10206, 2487, 0))

    def test_batch_contract(self):
        star = source(min(families(tuple("abc")), key=len))
        profile = Profile({"input": star})
        witness = Index(profile.build())
        self.assertEqual(bounds(profile, witness, {}), {})
        pair = frozenset("ab")
        expected = (pair, frozenset("abc"))
        self.assertEqual(bounds(profile, witness, {"first": pair, "also": pair}),
                         {"first": expected, "also": expected})
        for invalid in ("", "ax"):
            with self.assertRaises(ValueError):
                bounds(profile, witness, {"bad": frozenset(invalid)})
        with self.assertRaises(ValueError):
            bounds(profile, source(max(families(tuple("abc")), key=len)), {"pair": pair})

    def test_union_not_jointly_attainable(self):
        oracle = Oracle("abcde")
        inputs = [next(t for t in families(tuple(s)) if frozenset(s[:2]) in t)
                  for s in ("acd", "bce")]
        allowed = [oracle.all[i] for i in oracle.solutions(inputs)]
        self.assertEqual(len(allowed), 22)
        self.assertEqual(outcomes(allowed, frozenset("ab")),
                         set(map(frozenset, ("ab", "abc", "abcd", "abce"))))
        self.check_profile(oracle, inputs)
