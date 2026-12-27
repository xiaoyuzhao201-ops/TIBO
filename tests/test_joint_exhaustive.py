"""Independent binary-tree and whole-assignment enumeration for joint frontiers."""
from functools import cache
from itertools import product
import unittest

from tests.test_bounds_exhaustive import constraints, solution_classes
from tests.test_common_exhaustive import Oracle, clusters, families, restrict, source
from tibo.joint import classes, frontiers
from tibo.systematics.common import Incompatible, Profile
from tibo.systematics.tree import Index


def binary_trees(oracle, allowed):
    """A rooted hierarchy without unary nodes is binary iff it has 2n-1 vertices."""
    return [oracle.all[i] for i in allowed if len(oracle.all[i]) == 2 * len(oracle.labels) - 1]


def profile_for(inputs):
    return Profile({str(i): source(t) for i, t in enumerate(inputs)})


def nondominated(counts):
    return tuple(sorted((g, l) for g, l in counts
                        if not any(x <= g and y <= l and (x, y) != (g, l) for x, y in counts)))


@cache
def assignments(family, data):
    """Enumerate free assignments without a subtree recurrence or local pruning."""
    root = max(family, key=len)
    edges = [(min((p for p in family if child < p), key=len), child)
             for child in family if child != root]
    state = {frozenset([label]): value for label, value in data}
    free = tuple(family.difference(state))
    pairs = [set(), set()]
    for values in product((0, 1), repeat=len(free)):
        state.update(zip(free, values))
        gains = losses = 0
        for parent, child in edges:
            if state[parent] < state[child]:
                gains += 1
            elif state[parent] > state[child]:
                losses += 1
        pairs[state[root]].add((gains, losses))
    return pairs


@cache
def signature(family, data):
    return tuple(nondominated(counts) for counts in assignments(family, data))


def direct_optimum(family, data, root, gain, loss):
    """Minimize over the raw assignments, before removing dominated pairs."""
    choices = [(gain * g + loss * l, state, (g, l))
               for state, pairs in enumerate(assignments(family, data))
               if root is None or root == state for g, l in pairs]
    cost = min(score for score, _, _ in choices)
    states = {state for score, state, _ in choices if score == cost}
    pairs = {pair for score, _, pair in choices if score == cost}
    return cost, tuple(sorted(states)), tuple(sorted(pairs))


def patterns(labels):
    for values in product((None, 0, 1), repeat=len(labels)):
        yield tuple((x, y) for x, y in zip(labels, values) if y is not None)


def scores(signatures):
    """Best total transitions fixing root 0, then allowing either root."""
    return (min(g + l for a, _ in signatures for g, l in a),
            min(g + l for pair in signatures for front in pair for g, l in front))


class JointExhaustive(unittest.TestCase):
    def setUp(self):
        self.profiles = self.queries = self.multiple = self.tradeoffs = self.coupled = 0

    def check(self, oracle, inputs, observations):
        candidates = binary_trees(oracle, oracle.solutions(inputs))
        if not candidates:
            return
        profile = profile_for(inputs)
        self.profiles += 1
        for data in observations:
            expected = frozenset(signature(tree, data) for tree in candidates)
            actual = frontiers(profile, dict(data))
            self.assertIsInstance(actual, frozenset)
            self.assertEqual(actual, expected, (inputs, data))
            self.queries += 1
            self.multiple += len(expected) > 1
            self.tradeoffs += any(len(front) > 1 for pair in expected for front in pair)
            self.coupled += len(expected) < len({a for a, b in expected}) * len({b for a, b in expected})

    def test_all_small_constraints_and_partial_observations(self):
        for n in (2, 3, 4):
            oracle = Oracle("abcd"[:n])
            star = min(oracle.all, key=len)
            triples = constraints(oracle)
            observations = list(patterns(oracle.labels))
            for mask in range(1 << len(triples)):
                inputs = [star] + [t for i, t in enumerate(triples) if mask & (1 << i)]
                self.check(oracle, inputs, observations)
        self.assertEqual((self.profiles, self.queries), (139, 10971))
        self.assertEqual((self.multiple, self.tradeoffs, self.coupled), (1246, 1550, 102))

    def test_five_label_solution_classes(self):
        oracle = Oracle("abcde")
        observations = list(patterns(oracle.labels))
        for i, inputs in enumerate(solution_classes(oracle).values()):
            # Complete, complementary and partially observed patterns. The fourth
            # rotates through all 243 partial assignments across the class list.
            cases = [tuple(zip(oracle.labels, values)) for values in ((0, 1, 0, 1, 0),
                                                                     (1, 0, 1, 0, 1))]
            cases.extend([(("a", 1), ("c", 0), ("e", 1)), observations[i % len(observations)]])
            self.check(oracle, inputs, cases)
        self.assertEqual((self.profiles, self.queries), (856, 3424))
        self.assertEqual((self.multiple, self.tradeoffs, self.coupled), (2560, 2448, 1441))

    def test_four_overlapping_inputs(self):
        oracle = Oracle("abcdef")
        domains = list(map(frozenset, ("abcd", "abef", "cdef", "bcde")))
        cases = [tuple(zip(oracle.labels, (0, 1, 1, 0, 1, 0))),
                 (("a", 1), ("b", 0), ("d", 0), ("f", 1))]
        for i in range(0, len(oracle.all), 17):
            inputs = [restrict(oracle.all[i], d) for d in domains]
            self.check(oracle, inputs, cases)
        self.assertEqual((self.profiles, self.queries), (162, 324))
        self.assertEqual((self.multiple, self.tradeoffs, self.coupled), (202, 272, 143))

    def test_no_shortcut_for_empty_observations_or_incomplete_search(self):
        inputs = [next(t for t in families(tuple(s)) if frozenset(s[:2]) in t)
                  for s in ("abc", "acd", "cdb")]
        with self.assertRaises(Incompatible):
            frontiers(profile_for(inputs), {})
        profile = profile_for([min(families(tuple("abcd")), key=len)])
        with self.assertRaisesRegex(ValueError, "budget"):
            frontiers(profile, {"a": 1, "b": 0}, limit=1)
        for invalid in ({"x": 0}, {"a": 2}, {"a": True}, {"a": None}):
            with self.assertRaises(ValueError):
                frontiers(profile, invalid)

    def test_asymmetric_costs_and_ties(self):
        oracle = Oracle("abcd")
        inputs = [min(oracle.all, key=len)]
        profile = profile_for(inputs)
        candidates = binary_trees(oracle, oracle.solutions(inputs))
        self.assertEqual(len(candidates), 15)
        for data in patterns(oracle.labels):
            result = frontiers(profile, dict(data))
            for root, (gain, loss) in product((0, 1, None), ((1, 1), (1, 3), (2, 1))):
                expected = {direct_optimum(tree, data, root, gain, loss) for tree in candidates}
                self.assertEqual(classes(result, root, gain, loss), sorted(expected))

    def example(self, labels, triples, ones):

        oracle = Oracle(labels)
        inputs = [min(oracle.all, key=len)]
        inputs.extend(next(t for t in families(tuple(s)) if frozenset(s[:2]) in t)
                      for s in triples)
        profile = profile_for(inputs)
        data = tuple((x, int(x in ones)) for x in labels)
        feasible = oracle.solutions(inputs)
        required = frozenset.intersection(*(oracle.all[i] for i in feasible))
        witness = frozenset(clusters(Index(profile.build())).values())
        binary = binary_trees(oracle, range(len(oracle.all)))
        exact = binary_trees(oracle, feasible)
        build_only = [tree for tree in binary if witness <= tree]
        relaxed = [tree for tree in binary if required <= tree]
        pools = (build_only, exact, relaxed)
        results = [frozenset(signature(tree, data) for tree in pool) for pool in pools]
        self.assertEqual(frontiers(profile, dict(data)), results[1])
        return list(map(len, pools)), list(map(scores, results))

    def test_refining_build_can_overestimate(self):
        sizes, minima = self.example("abcd", ["abc"], "ad")
        self.assertEqual(sizes, [3, 5, 15])
        self.assertEqual(minima, [(2, 2), (1, 1), (1, 1)])

    def test_relaxing_to_intersection_can_underestimate(self):
        sizes, minima = self.example("abcde", ["abc", "abd"], "ac")
        self.assertEqual(sizes, [15, 21, 105])
        self.assertEqual(minima, [(2, 2), (2, 2), (1, 1)])
