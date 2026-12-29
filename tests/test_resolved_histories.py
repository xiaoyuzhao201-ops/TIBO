"""Exhaustive labeled binary trees and literal positions on small synthetic examples."""

import json
import unittest
from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction
from functools import lru_cache
from itertools import product

from study.g62.independent.canonical import result as deduplicated
from study.g62.independent.census import cumulative, interval
from study.g62.independent.pareto import EDGE, refinements, spectra
from study.g62.independent.pareto import result as weighted
from tibo import ROOT
from tibo.character import RATES, ROOTS, compact, frontiers, optimum
from tibo.choice_frontiers import dist, resolve
from tibo.choice_histories import applies, evaluate, locations, phases
from tibo.eminium import BLOCK, decision, pick
from tibo.placement_dp import score, shape, terminal, winners
from tibo.placement_input import Space
from tibo.resolution_count import grafts, local, resolutions
from tibo.resolution_domains import assignment, degree_census, enumerate_trees, setup
from tibo.resolution_inverse import Inverse, parse
from tibo.resolution_layouts import distribution
from tibo.resolution_unique import distinct, merge
from tibo.resolution_witness import check_refinement, newick, skeleton, witness
from tibo.resolution_witness import replace as substitute

FIX = json.loads((ROOT / "tests/fixtures/g62/placements.json").read_text())


def insert_at_edge(tree, tip):
    yield tree, tip
    if isinstance(tree, tuple):
        x, y = tree
        for z in insert_at_edge(x, tip):
            yield z, y
        for z in insert_at_edge(y, tip):
            yield x, z


@lru_cache(None)
def expand(kids):
    if len(kids) == 1:
        return kids
    return tuple(z for t in expand(kids[:-1]) for z in insert_at_edge(t, kids[-1]))


def literal(tree, key):
    if not tree.children[key]:
        yield key
        return
    for choices in product(*(literal(tree, x) for x in tree.children[key])):
        for t in expand(tuple(range(len(choices)))):
            yield substitute(t, choices)


def fixture(kind):
    data = FIX[kind]
    return Space(
        data["root"],
        data["parent"],
        data["anchors"],
        {b: tuple(v) for b, v in data["blocks"].items()},
        {b: tuple(v) for b, v in data["options"].items()},
    )


def raw_positions(s):
    for points in product(*s.options.values()):
        owners = dict(zip(s.options, points, strict=True))
        yield owners, s.realize(owners)


def canonical(t):
    return tuple(sorted((canonical(v) for v in t), key=repr)) if isinstance(t, tuple) else t


def alternate(parts, obs, compute):
    s = parts[0]
    anchors = defaultdict(list)
    for u, node in s.anchors.items():
        anchors[node].append(u)
    config = (
        s.parent,
        anchors,
        s.blocks,
        {i: {b: frozenset(c) for b, c in p.options.items()} for i, p in enumerate(parts)},
    )
    return spectra(compute(config, obs))


def boxes(s, entries):
    return [
        replace(s, options={b: tuple(v) for b, v in zip(s.options, opts, strict=True)})
        for opts in entries
    ]


class BinaryTests(unittest.TestCase):
    def test_all_stars_with_unknowns_and_asymmetry(self):
        for d in FIX["stars"]:
            skeletons = expand(tuple(range(d)))
            self.assertEqual(len(skeletons), resolutions(d))
            for state in product((None, 0, 1), repeat=d):
                actual = [frontiers(substitute(t, state)) for t in skeletons]
                independently = refinements(tuple(sorted(EDGE[x] for x in state)), False)
                for cost, rate in RATES.items():
                    main = local([terminal([x], rate) for x in state], rate, True)
                    for root in ROOTS:
                        raw = Counter(optimum(f, root, cost) for f in actual)
                        folded = Counter()
                        for msg, n in main.items():
                            folded[winners(msg, root, rate)] += n
                        self.assertEqual(raw, folded)
                        alt = Counter()
                        for f, n in independently:
                            alt[optimum(f, root, cost)] += n
                        self.assertEqual(raw, alt)

    def test_suppressed_root(self):
        self.assertEqual(grafts(2, 1, True), (2, 1))
        self.assertEqual(grafts(2, 1, False), (3, 0))
        states = [1, 1, None]
        raw = local([terminal([q], (1, 1)) for q in states], (1, 1), True)
        self.assertEqual({winners(k, "0", (1, 1))[0]: n for k, n in raw.items()}, {1: 1, 2: 2})
        with self.assertRaises(ValueError):
            local([terminal([1], (1, 1))], (1, 1), True)

    def test_all_placements_and_binary_classes(self):
        for key in ("mixed", "branching"):
            s = fixture(key)
            units = s.check()
            named = list(raw_positions(s))
            candidates = [list(literal(t, t.root)) for _, t in named]
            total = sum(map(len, candidates))
            self.assertEqual(total, degree_census(s))

            unique = {canonical(t) for group in candidates for t in group}
            if key == "mixed":
                self.assertEqual(dict(trees=len(unique), pairs=total), FIX["mixed_counts"])
            inv = Inverse([s])
            references = Counter(canonical(t) for group in candidates for t in group)
            for tree, num in references.items():
                self.assertEqual(parse(newick(tree) + ";"), tree)
                self.assertEqual(inv.recover(tree)[0], num)
            self.assertLess(len(unique), total)
            self.assertEqual(distinct(merge([s]), {}, "1:1", True), len(unique))
            for obs in FIX[key]["labels"]:
                inputs = {u: obs.get(u) for u in units}
                classes = [
                    [frontiers(substitute(t, inputs)) for t in group] for group in candidates
                ]
                original = [frontiers(shape(t, obs)) for x, t in named]
                pairs = alternate([s], obs, weighted)
                trees = alternate([s], obs, deduplicated)
                single = [frontiers(substitute(t, inputs)) for t in unique]
                for cost in RATES:
                    clean = distinct(merge([s]), obs, cost)
                    full, _, _ = enumerate_trees(s, obs, cost)
                    by_pos, _ = distribution(s, obs, cost)
                    for r in ROOTS:
                        self.assertEqual(clean[r], Counter(optimum(f, r, cost) for f in single))
                        hist = Counter()
                        positions = Counter()
                        visited = set()
                        for base, bunch in zip(original, classes, strict=True):
                            results = [optimum(x, r, cost) for x in bunch]
                            hist.update(results)
                            positions[optimum(base, r, cost), tuple(sorted(set(results)))] += 1
                        self.assertEqual({k: n for k, (n, i) in full[r].items()}, hist)
                        self.assertEqual(
                            {(x, compact(z)): i for (x, z), i in hist.items()}, pairs[r, cost]
                        )
                        self.assertEqual(
                            {(x, compact(z)): i for (x, z), i in clean[r].items()}, trees[r, cost]
                        )
                        self.assertEqual({k: n for k, (n, i) in by_pos[r].items()}, positions)
                        for result, (n, i) in full[r].items():
                            src, trail = skeleton(s, obs, cost, i)
                            text = witness(src, trail, obs, cost, r, result)
                            self.assertTrue(text.endswith(";"))
                            visited.add(text)
                        self.assertEqual(len(visited), len(hist))

    def test_constrained_union(self):
        s = fixture("mixed")
        for pattern in FIX["forbidden_boxes"]:
            with self.assertRaises(ValueError):
                merge(boxes(s, pattern))
        for pattern in FIX["combined_boxes"]:
            parts = boxes(s, pattern)
            unique = {
                canonical(t)
                for part in parts
                for a, tree in raw_positions(part)
                for t in literal(tree, tree.root)
            }
            inv = Inverse(parts)
            expected = Counter(
                canonical(t)
                for part in parts
                for a, tree in raw_positions(part)
                for t in literal(tree, tree.root)
            )
            for t, k in expected.items():
                self.assertEqual(inv.recover(t)[0], k)
            for obs in FIX["mixed"]["labels"]:
                labels = {u: obs.get(u) for u in s.check()}
                fronts = [frontiers(substitute(t, labels)) for t in unique]
                second = alternate(parts, obs, deduplicated)
                for cost in RATES:
                    first = distinct(merge(parts), obs, cost)
                    for r in ROOTS:
                        expected = Counter(optimum(f, r, cost) for f in fronts)
                        self.assertEqual(expected, first[r])
                        self.assertEqual(
                            {(x, compact(z)): k for (x, z), k in expected.items()}, second[r, cost]
                        )

    def test_rational_cost_witnesses(self):
        s = fixture("mixed")
        obs = FIX["mixed"]["labels"][0]
        for rate in FIX["probe_rates"]:
            rates = tuple(rate)
            scores, _, _ = enumerate_trees(s, obs, rates)
            unique = distinct(merge([s]), obs, rates)
            for r in ROOTS:
                self.assertEqual(scores[r].keys(), unique[r].keys())
                for item, (count, index) in scores[r].items():
                    tree, trace = skeleton(s, obs, rates, index)
                    self.assertTrue(witness(tree, trace, obs, rates, r, item).endswith(";"))
        with self.assertRaises(ValueError):
            distinct(merge([s]), obs, (1, 0))

    def test_support_for_a_single_gain(self):
        for original in FIX["interval_examples"]:
            front = tuple(tuple(tuple(v) for v in side) for side in original)
            for root in ROOTS:
                support = interval(front, root)
                counts = Counter({support: 5})
                for a, b, exact, n in cumulative(counts):
                    r = a if exact else a + 1 if b == "inf" else (a + b) / 2
                    _, actual = evaluate(front, root, r)
                    self.assertEqual(n, 5 * int(any(g == 1 for x, g, l in actual)))


class PlacementTests(unittest.TestCase):
    def test_all_multifurcating_histories(self):
        for kind in ("mixed", "branching"):
            s = fixture(kind)
            for obs in FIX[kind]["labels"]:
                trees = [(owners, frontiers(shape(tree, obs))) for owners, tree in raw_positions(s)]
                expected = Counter(f for owners, f in trees)
                self.assertEqual({f: n for f, (n, owner) in dist(s, obs).items()}, expected)
                for cost in RATES:
                    data, witnesses, stats = score(s, obs, cost)
                    for root in ROOTS:
                        raw = Counter(optimum(f, root, cost) for owners, f in trees)
                        self.assertEqual({k: n for k, (n, ex) in data[root].items()}, raw)
                for root in ROOTS:
                    record, options = phases(expected, root)
                    for left, right, singleton, count in options:
                        r = left if singleton else left + 1 if right is None else (left + right) / 2
                        direct = 0
                        for owners, f in trees:
                            self.assertEqual(decision(f, root, r), evaluate(f, root, r))
                            active = tuple(
                                sorted(
                                    (k, i, j)
                                    for k, i, j, a, b in locations(f, root)
                                    if applies(r, a, b)
                                )
                            )
                            self.assertEqual(evaluate(f, root, r)[1], active)
                            direct += any(i == 1 for k, i, j in active)
                        self.assertEqual(count, direct)
                if kind == "branching":
                    selected = resolve(s, obs, "pair", ("r", "c"))
                    self.assertEqual(
                        {f: n for f, (n, owner) in selected.items()},
                        Counter(f for o, f in trees if o["pair"] != "a"),
                    )

    def test_presence_and_absence(self):
        s = fixture("mixed")
        self.assertEqual(len(s.check()), 6)
        with self.assertRaises(ValueError):
            replace(s, options={"pair": ("r",), "third": ()}).check()
        with self.assertRaises(ValueError):
            replace(s, options={"pair": ("a", "r"), "third": ("a",)}).check()
        with self.assertRaises(ValueError):
            replace(s, blocks={"pair": ("x",), "third": ("f",)}).check()
        with self.assertRaises(ValueError):
            s.realize({"pair": "a"})
        with self.assertRaises(ValueError):
            score(s, {"x": 2}, "1:1")
        with self.assertRaises(ValueError):
            resolve(s, {}, "pair", ())
        remap = replace(s, options={BLOCK: ("r", "a")}, blocks={BLOCK: ("d", "e")})
        self.assertEqual(
            pick(remap, dict(block="", domain="maximal", owners="*", n="1")), ("r", "a")
        )
        self.assertEqual(
            pick(remap, dict(block="", domain="gap", owners="", n="0", placements="0")), ()
        )
        with self.assertRaises(ValueError):
            pick(remap, dict(block="", domain="other", owners="", n="0", placements="0"))
        with self.assertRaises(ValueError):
            evaluate((((1, 0),), ((0, 0),)), "0", Fraction(0))
        tree = next(raw_positions(s))[1]
        with self.assertRaises(ValueError):
            check_refinement(("x", "x"), tree)
        with self.assertRaises(ValueError):
            assignment(s, setup(s, {})[-1], s.count)
