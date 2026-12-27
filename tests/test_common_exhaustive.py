"""Independent finite oracle for the common rooted-tree algorithms.

Trees are unordered laminar families. Exhaustion includes every possible root
partition, not just binary resolutions. The oracle never calls BUILD, MRCA,
projected_splits or the implementation's compatibility checks.
"""
from functools import cache
from itertools import combinations, product
import unittest

from tibo.systematics.common import Incompatible, Profile, strict
from tibo.systematics.tree import Index


def partitions(labels):
    """Insert the first symbol either alone or into each existing block."""
    if not labels:
        yield ()
        return
    first, *rest = labels
    for parts in partitions(rest):
        yield ((first,),) + parts
        for i, group in enumerate(parts):
            yield parts[:i] + ((first,) + group,) + parts[i + 1:]


@cache
def families(labels):
    root = frozenset([frozenset(labels)])
    if len(labels) == 1:
        return (root,)
    return tuple(root.union(*children)
                 for parts in partitions(labels) if len(parts) > 1
                 for children in product(*(families(block) for block in parts)))


@cache
def source(family):
    """Encode an input family by finding the unique minimal strict superset."""
    rows = []
    for cluster in family:
        parent = min((p for p in family if cluster < p), key=len, default=())
        rows.append(dict(id="".join(sorted(cluster)), parent="".join(sorted(parent)),
                         sample=next(iter(cluster)) if len(cluster) == 1 else ""))
    return Index(rows)


def clusters(tree):
    """Decode using raw parent pointers only."""
    below = {key: set() for key in tree.records}
    for row in tree.records.values():
        if row["sample"]:
            key = row["id"]
            while key:
                below[key].add(row["sample"])
                key = tree.records[key]["parent"]
    return {key: frozenset(group) for key, group in below.items()}


def restrict(family, labels):
    return frozenset(c & labels for c in family if c & labels)


def resolution(family, trio):
    """Two labels in a proper clade resolve the trio. None denotes a fan."""
    labels = frozenset(trio)
    return next((pair for c in family if len(pair := c & labels) == 2), None)


def requirements(a, b, c):
    return ((a, b, c, True), (a, b, c, False), (a, c, b, False), (b, c, a, False))


class Oracle:
    def __init__(self, labels):
        self.labels = tuple(labels)
        self.all = families(self.labels)
        self.trios = list(combinations(self.labels, 3))
        self.restrictions = {}
        self.shapes = {trio: tuple(resolution(t, trio) for t in self.all) for trio in self.trios}

    def solutions(self, sources):
        feasible = set(range(len(self.all)))
        for family in sources:
            if family not in self.restrictions:
                labels = max(family, key=len)
                self.restrictions[family] = {i for i, t in enumerate(self.all)
                                             if family <= restrict(t, labels)}
            feasible.intersection_update(self.restrictions[family])
        return feasible


class Exhaustive(unittest.TestCase):
    def setUp(self):
        # Feasible profiles, subsets, projected optional keys, overlapping
        # optional chains, and failures of commuting projection with consensus.
        self.counts = [0] * 5

    def test_oracle(self):
        for n, count in enumerate((1, 1, 4, 26, 236, 2752), 1):
            trees = families(tuple("abcdef"[:n]))
            self.assertEqual(len(trees), count)
            self.assertEqual(len(set(trees)), count)

    def check_profile(self, oracle, inputs):
        profile = Profile({str(i): source(family) for i, family in enumerate(inputs)})
        feasible = oracle.solutions(inputs)
        if not feasible:
            with self.assertRaises(Incompatible):
                Index(profile.build())
            for trio in oracle.trios:
                for req in requirements(*trio):
                    with self.assertRaises(Incompatible, msg=repr(req)):
                        Index(profile.build(req))
            return
        self.counts[0] += 1
        allowed = {oracle.all[i] for i in feasible}
        build = Index(profile.build())
        original = clusters(build)
        witness = frozenset(original.values())
        self.assertIn(witness, allowed)
        required = frozenset.intersection(*allowed)
        reports = [(frozenset(combo), {}) for n in range(len(oracle.labels) + 1)
                   for combo in combinations(oracle.labels, n)]
        kernel, optional, info = strict(profile, build, reports)
        self.assertEqual(frozenset(clusters(kernel).values()), required)
        self.assertEqual(set(optional), {k for k, c in original.items() if c not in required})
        self.assertEqual(info["optional_clades"], len(optional))
        self.assertEqual(info["strict_clades"], sum(1 < len(c) < len(oracle.labels) for c in required))

        forced = flexible = unresolved = 0
        for trio in oracle.trios:
            shapes = {oracle.shapes[trio][i] for i in feasible}
            shown = resolution(witness, trio)
            if shown is None:
                unresolved += 1
            elif shapes == {shown}:
                forced += 1
            else:
                flexible += 1
            for x, y, z, fan in requirements(*trio):
                expected = None if fan else frozenset((x, y))
                req = (x, y, z, fan)
                if expected not in shapes:
                    with self.assertRaises(Incompatible, msg=repr(req)):
                        Index(profile.build(req))
                else:
                    result = frozenset(clusters(Index(profile.build(req))).values())
                    self.assertIn(result, allowed)
                    self.assertEqual(resolution(result, trio), expected)
        self.assertEqual((info["forced"], info["flexible"], info["unresolved"]),
                         (forced, flexible, unresolved))
        self.check_certificates(profile, oracle, original, allowed, feasible,
                                frozenset(oracle.labels), optional)
        for subset, report in reports:
            # Restrict *each* feasible tree before intersecting. An edge lost
            # globally may still have a mandatory projection onto this subset.
            consensus = frozenset.intersection(*(restrict(t, subset) for t in allowed))
            projected = {k: c & subset for k, c in original.items() if c & subset}
            self.assertEqual(set(report), {k for k, c in projected.items() if c not in consensus},
                             (subset, original, consensus))
            self.assertEqual({c for k, c in projected.items() if k not in report}, consensus)
            self.counts[1] += 1
            self.counts[2] += len(report)
            self.counts[3] += len(report) > len({projected[k] for k in report})
            self.counts[4] += consensus != restrict(required, subset)
            self.check_certificates(profile, oracle, original, allowed, feasible, subset, report)

    def check_certificates(self, profile, oracle, original, allowed, feasible, subset, report):
        for k, (a, b, c) in report.items():
            self.assertEqual(len({a, b, c}), 3)
            self.assertTrue({a, b, c} <= subset)
            self.assertTrue({a, b} <= original[k])
            self.assertNotIn(c, original[k])
            trio = tuple(sorted([a, b, c]))
            self.assertTrue(any(oracle.shapes[trio][i] is None for i in feasible))
            counter = frozenset(clusters(Index(profile.build((a, b, c, True)))).values())
            self.assertIn(counter, allowed)
            self.assertNotIn(original[k] & subset, restrict(counter, subset))
            self.assertIsNone(resolution(counter, trio))

    def test_tiny_profiles(self):
        for labels in ("a", "ab", "abc"):
            oracle = Oracle(labels)
            for tree in oracle.all:
                self.check_profile(oracle, [tree])

    def test_pairwise_but_not_jointly_compatible(self):
        oracle = Oracle("abcd")
        # ab|c, ac|d, cd|b each share only two labels with the other sources.
        inputs = [next(t for t in families(tuple(labels)) if frozenset(labels[:2]) in t)
                  for labels in ("abc", "acd", "cdb")]
        for pair in combinations(inputs, 2):
            self.assertTrue(oracle.solutions(pair))
            self.check_profile(oracle, pair)
        self.assertFalse(oracle.solutions(inputs))
        self.check_profile(oracle, inputs)

    def test_restriction_and_intersection_do_not_commute(self):
        oracle = Oracle("abcd")
        star = min(oracle.all, key=len)
        pair = frozenset("ab")
        triple = next(t for t in families(tuple("abc")) if pair in t)
        profile = Profile({"star": source(star), "triple": source(triple)})
        build = Index(profile.build())
        focal = frozenset("abc")
        report = {}
        kernel, optional, _ = strict(profile, build, [(focal, report)])
        self.assertEqual({clusters(build)[k] for k in optional}, {pair})
        self.assertNotIn(pair, restrict(clusters(kernel).values(), focal))
        self.assertIn(pair, restrict(clusters(build).values(), focal))
        self.assertEqual(report, {})

    def test_projected_chain_keeps_every_original_key(self):
        star = min(families(tuple("abcd")), key=len)
        chain = {frozenset("bc"), frozenset("bcd")}
        other = next(t for t in families(tuple("bcde")) if chain <= t)
        profile = Profile({"star": source(star), "chain": source(other)})
        build = Index(profile.build())
        focal = frozenset("abc")
        report = {}
        strict(profile, build, [(focal, report)])
        self.assertEqual({clusters(build)[k] for k in report}, chain)
        for a, b, c in report.values():
            self.assertEqual(({a, b}, c), ({"b", "c"}, "a"))

    def test_all_four_label_constraints(self):
        oracle = Oracle("abcd")
        star = min(oracle.all, key=len)
        triples = [t for trio in oracle.trios for t in families(trio) if len(t) == 5]
        self.assertEqual(len(triples), 12)
        for mask in range(1 << len(triples)):
            inputs = [star] + [t for i, t in enumerate(triples) if mask & (1 << i)]
            with self.subTest(mask=mask):
                self.check_profile(oracle, inputs)
        self.assertEqual(self.counts, [134, 2144, 24, 0, 12])

    def test_every_pair_overlapping_in_three_labels(self):
        oracle = Oracle("abcde")
        for a, b in product(families(tuple("abcd")), families(tuple("bcde"))):
            with self.subTest(first=a, second=b):
                self.check_profile(oracle, (a, b))
        self.assertEqual(self.counts, [382, 12224, 760, 48, 404])

    def test_four_overlapping_sources(self):
        oracle = Oracle("abcdef")
        domains = list(map(frozenset, ("abcd", "abef", "cdef", "bcde")))
        for i in range(0, len(oracle.all), 17):
            inputs = [restrict(oracle.all[i], domain) for domain in domains]
            with self.subTest(index=i):
                self.check_profile(oracle, inputs)
        self.assertEqual(self.counts, [162, 10368, 318, 0, 210])
