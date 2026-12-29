"""G56. Exhaustive counterexamples and links between real panel, member and position tables."""

import json
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from tibo.choice_intersections_count import Join, conflict, local_domains, shared
from tibo.choice_intersections_input import RESULTS, Option, enumerate_choices, maximal
from tibo.choice_intersections_patterns import check_lifts
from tibo.choice_intersections_whole import filter_choices, histogram, multiplicity
from tibo.early_decisions import source
from tibo.sensitivity_results import PANELS
from tibo.systematics import rows

TOY = json.loads((Path(__file__).parent / "fixtures/g56/cases.json").read_text())


def graph(case):
    result = defaultdict(set)
    for a, b in case["edges"]:
        result[a].add(b)
        result[b].add(a)
    return result


def build(sets, adj):
    groups = {}
    for p, options in sets.items():
        legal = []
        for mask in product([False, True], repeat=len(options)):
            selected = frozenset(v for v, b in zip(options, mask) if b)
            if all(not (adj[v] & selected) for v in selected):
                legal.append(selected)
        maximal_sets = [s for s in legal if not any(s < t for t in legal)]
        target = max(map(len, legal))
        family = frozenset(options)
        expected = set(maximal_sets)
        assert set(enumerate_choices(family, adj)) == expected
        choices = groups[p] = [
            Option(p, i, s, family - s, len(s) == target, p) for i, s in enumerate(maximal_sets)
        ]
        maximal(choices, family, adj)
    return groups


def table(name):
    suffix = ".tsv.gz" if (RESULTS / (name + ".tsv.gz")).exists() else ".tsv"
    return rows(source(RESULTS, name + suffix))


class ToyIntersectionTests(unittest.TestCase):
    def test_pairwise_choosable_need_not_be_jointly_choosable(self):
        case = TOY["cycle"]
        adj = graph(case)
        groups = build(case["panels"], adj)
        join = Join(groups, lambda a, b: not conflict(a, b, adj))
        for pair in combinations(groups, 2):
            self.assertEqual(join.count(join.state(pair)), 2)
        self.assertEqual(join.count(join.state(groups)), 0)

    def test_no_shared_term_can_still_conflict(self):
        case = TOY["disjoint"]
        adj = graph(case)
        groups = build(case["panels"], adj)
        a, b = (v[0] for v in groups.values())
        self.assertFalse(shared(a, b))
        self.assertTrue(conflict(a, b, adj))
        with self.assertRaises(ValueError):
            check_lifts({p: frozenset(v) for p, v in case["panels"].items()}, adj, groups)

    def test_pairwise_intersecting_position_sets_can_have_no_joint_point(self):
        domains = {p: {"block": frozenset(v)} for p, v in TOY["root"].items()}
        groups = {p: [Option(p, 0, frozenset(), frozenset(), True, p)] for p in domains}
        for pair in combinations(domains, 2):
            self.assertEqual(len(list(local_domains(groups, domains, pair))), 1)
        self.assertEqual(list(local_domains(groups, domains, domains)), [])

    def test_nested_vertices_and_maxima(self):
        case = TOY["extension"]
        adj = graph(case)
        groups = build(case["panels"], adj)
        _, patterns = check_lifts({p: frozenset(v) for p, v in case["panels"].items()}, adj, groups)
        self.assertEqual(patterns["p"].keys(), patterns["q"].keys())
        self.assertNotEqual(
            sum(x.maximum for x in groups["p"]), sum(x.maximum for x in groups["q"])
        )
        with self.assertRaises(ValueError):
            maximal(groups["q"][:-1], frozenset(case["panels"]["q"]), adj)
        case = TOY["maximal_only"]
        adj = graph(case)
        groups = build(case["panels"], adj)
        join = Join(groups, lambda a, b: not conflict(a, b, adj))
        self.assertEqual(join.count(join.state(groups)), 1)
        self.assertEqual(join.count(join.state(groups, maximum=True)), 0)

    def test_only_fixed_split_choices_allow_component_multiplication(self):
        case = TOY["whole"]
        adj = graph(case)
        fixed = frozenset(case["fixed"])
        parts = build(case["pieces"], adj)
        admitted = []
        all_choices = list(product(*parts.values()))
        expected = Counter()
        for x in case["conditions"]:
            forced, _, allowed = filter_choices(fixed, parts, adj, {x})
            observed = Counter()
            for options in all_choices:
                keep = fixed.union(*(r.kept for r in options))
                if not (adj[x] & keep):
                    observed[len(keep)] += 1
                    expected[options] += 1
            if forced:
                self.assertFalse(observed)
                self.assertEqual(x, "z")
            else:
                self.assertEqual(histogram(len(fixed), parts, allowed), observed)
                admitted.append(allowed)
        self.assertEqual(len(expected), 2)
        self.assertEqual(len(all_choices), 4)
        self.assertEqual(multiplicity(4, admitted), {0: 2, 1: 2})
        self.assertEqual(multiplicity(4, admitted + admitted[:1]), {0: 2, 1: 1, 2: 1})


class PanelIntersections(unittest.TestCase):
    def test_lifts_and_global_compatibility(self):
        patterns = defaultdict(dict)
        for r in table("patterns"):
            key = r["layer"], r["panel"]
            self.assertNotIn(r["pattern"], patterns[key])
            patterns[key][r["pattern"]] = r["plan"]
        self.assertEqual(sum(map(len, patterns.values())), 206)
        observed = set()
        for r in table("subsets"):
            layer = r["layer"]
            mask = int(r["mask"])
            observed.add((layer, mask))
            panels = tuple(p for i, p in enumerate(PANELS) if mask & (1 << i))
            self.assertEqual(",".join(panels), r["panels"])
            shared_patterns = set.intersection(*(set(patterns[layer, p]) for p in panels))
            self.assertEqual(len(shared_patterns), int(r["compatible"]))
            self.assertEqual(r["compatible"], r["consistent"])
            self.assertEqual((r["maximum"], r["cross_only"]), ("1", "0"))
            if layer == "working" and mask == 63:
                self.assertEqual(
                    (r["total"], r["local"], r["compatible"]), ("50331648", "1572864", "8")
                )
        self.assertEqual(len(observed), 126)
        self.assertEqual({r["compatible"] for r in table("support")}, {"0", "1"})

    def test_six_and_seven_case_effects(self):
        six = {(r["layer"], r["plans"]): r for r in table("joint")}
        self.assertEqual(len(six), 9)
        for r in table("seven"):
            layer = r["layer"]
            base = six.pop((layer, r["plans"]))
            self.assertEqual(int(base["unique"]) + int(r["extra_unique"]), int(r["unique"]))
            self.assertEqual(
                int(r["unique"]), sum(int(r[k]) for k in ("both", "six", "whole", "only_joint"))
            )
            self.assertEqual((base["roots"], r["roots"]), ("2", "2"))
            self.assertEqual(
                (r["unique"], r["only_joint"]),
                ("6473", "1") if layer == "working" else ("1520", "0"),
            )
        self.assertFalse(six)
        self.assertEqual({r["node"] for r in table("seven_additional")}, {"i10-n09915"})
        covers = [int(r["mask"]) for r in table("additional_subsets") if r["ways"] == "1"]
        self.assertEqual(len(covers), 16)
        self.assertTrue(all(m & 88 == 88 for m in covers))

    def test_g40_all_counts_and_distinct_projection(self):
        actual = {(r["layer"], int(r["matches"])): int(r["count"]) for r in table("whole_coverage")}
        self.assertEqual(
            actual, {("working", 0): 5898232, ("working", 1): 8, ("strict", 0): 3, ("strict", 1): 1}
        )
        self.assertEqual({(r["maximum"], r["compatible"]) for r in table("whole")}, {("0", "1")})
        for name, fractions in (
            ("roots", (Fraction(7, 8), 1)),
            ("seven_roots", (Fraction(49, 418), Fraction(3, 64))),
        ):
            items = list(table(name))
            self.assertEqual(len(items), 4)
            for r in items:
                self.assertEqual(
                    Fraction(int(r["placements"]), int(r["prior"])),
                    fractions[r["layer"] == "strict"],
                )
                self.assertEqual(r["overlap"], "0")
