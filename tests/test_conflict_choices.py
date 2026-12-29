"""Enumerate all subsets and all values on small independent reference cases."""

import json
import unittest
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from types import SimpleNamespace

from study.g40.constraints.history import Target, read
from study.g40.constraints.solver import Layer
from study.g40.constraints.storage import digest
from tibo.conflict_choices import FAMILIES, MAXIMUM, Partition, Plans, add, histogram
from tibo.conflict_choices_layer import Case, analyze
from tibo.conflict_choices_results import ARCHIVE

FIXTURES = Path(__file__).parent / "fixtures/g44"


class ConflictChoices(unittest.TestCase):
    def test_independent_sets(self):
        for n, pairs in json.loads((FIXTURES / "graphs.json").read_text()):
            with self.subTest(n=n, edges=len(pairs)):
                vertices = [(str(i),) for i in range(n)]
                edges = [{vertices[x], vertices[y]} for x, y in pairs]
                graph = Partition(vertices, edges)
                sets = []
                for values in product((0, 1), repeat=n):
                    picked = frozenset(k for k, b in zip(vertices, values) if b)
                    if not any(edge <= picked for edge in edges):
                        sets.append(picked)
                for family in FAMILIES:
                    p = Plans(graph, family)
                    expected = {s for s in sets if not any(s < t for t in sets)}
                    if family == MAXIMUM:
                        expected = {s for s in sets if len(s) == max(map(len, sets))}
                    self.assertEqual(p.n, len(expected))
                    self.assertEqual(expected, {p.kept(i) for i in range(p.n)})
                    columns = []
                    for v, mask in p.includes.items():
                        self.assertEqual(
                            mask, sum(1 << i for i in range(p.n) if v in p.kept(i))
                        )
                        add(columns, mask)
                    groups = histogram(columns, p.all)
                    self.assertEqual(
                        {k: x.bit_count() for k, x in groups.items()},
                        Counter(len(x - graph.fixed) for x in expected),
                    )
                    with self.assertRaises(ValueError):
                        p.kept(p.n)

    def test_all_assignments(self):
        data = json.loads((FIXTURES / "layer.json").read_text())
        parent = {k: p for k, p, _ in data["nodes"]}
        targets = {
            k: Target(
                k, k, frozenset(), frozenset(row), ((0, row),), 2 ** len(row), "", ""
            )
            for k, _, row in data["nodes"]
        }
        frame = Layer(targets, parent)
        demands = frozenset(tuple(r) for r in data["requests"])
        case = Case(
            SimpleNamespace(frame=frame), "fixture", "example", "split", demands
        )
        keys = list(frame.variables())
        records = defaultdict(list)
        for bits in product((0, 1), repeat=len(keys)):
            take = {
                k: {b for (j, b), v in zip(keys, bits) if v and j == k} for k in parent
            }
            if any(not take[k] <= take[p] for k, p in parent.items() if p):
                continue
            if any(
                take[k] & take[j]
                for k, p in parent.items()
                for j, q in parent.items()
                if k != j and q == p
            ):
                continue
            kept = frozenset(
                (k, b, a) for k, b, a in demands if (b in take[k]) == (a == "in")
            )
            records[kept].append(take)
        maximal = {s for s in records if not any(s < t for t in records)}
        for r in analyze(case):
            plans = r.plans
            want = maximal
            if r.family == MAXIMUM:
                want = {s for s in want if len(s) == max(map(len, want))}
            self.assertEqual({plans.kept(i) for i in range(plans.n)}, want)
            totals = Counter()
            for i in range(plans.n):
                result = case.realize(plans, i, resolve=True)
                linked = records[result.active]
                unique = 0
                for k in parent:
                    self.assertEqual(
                        result.lower[k], set.intersection(*(x[k] for x in linked))
                    )
                    self.assertEqual(
                        result.upper[k], set.union(*(x[k] for x in linked))
                    )
                    unique += int(result.lower[k] == result.upper[k])
                totals[unique] += 1
            self.assertEqual({v: m.bit_count() for v, m in r.gains.items()}, totals)
            self.assertEqual(r.groups["p"].category, "fixed_changed")
            self.assertEqual(r.groups["q"].category, "some")
            self.assertEqual(r.groups["s"].category, "never")
            self.assertEqual(r.groups["t"].category, "fixed_same")
            self.assertEqual(case.free["m"], "h")
            self.assertEqual(len(case.changed["m"]), 2)


class Archive(unittest.TestCase):
    def test_scope_counts(self):
        for r in read(ARCHIVE / "manifest.tsv"):
            self.assertEqual(digest(ARCHIVE / r["file"]), r["sha256"])
        main = list(read(ARCHIVE / "split.tsv"))
        self.assertEqual(len(main), 206)
        self.assertEqual(sum(int(r["maximum"]) for r in main), 12)
        for name in ("summary.tsv", "split.tsv"):
            other = ARCHIVE.parent / "independent" / name
            self.assertEqual(
                Counter((ARCHIVE / name).read_text().splitlines()),
                Counter(other.read_text().splitlines()),
            )

    def test_locations_and_coverage(self):
        rows = [
            r
            for r in read(ARCHIVE / "locations.tsv.gz")
            if r["scope"] == "split" and r["locations"] != r["deferred_locations"]
        ]
        self.assertEqual(len(rows), 12)
        self.assertEqual({r["block"] for r in rows}, {"b49855e3ed099d2c17476"})
        for p in {r["panel"] for r in rows}:
            a, b = [r for r in rows if r["panel"] == p]
            self.assertEqual(a["deferred_locations"], b["deferred_locations"])
            x, y = [set(r["locations"].split(",")) for r in (a, b)]
            self.assertEqual({len(x), len(y)}, {5, 9})
            self.assertTrue(x.isdisjoint(y))
            self.assertEqual(
                set(a["deferred_locations"].split(",")) - x - y,
                {"i10-n00468", "i10-n00474"},
            )
        summaries = list(read(ARCHIVE / "summary.tsv"))
        self.assertTrue(
            all(int(r["fixed_changed"]) == int(r["some"]) == 0 for r in summaries)
        )
        broad = next(
            r
            for r in summaries
            if r["scope"] == "all"
            and r["layer"] == "working"
            and r["family"] == "maximal"
        )
        self.assertEqual(int(broad["plans"]), 5898240)
