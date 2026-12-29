"""Independent interval enumeration and the real G28/G37 membership baseline."""

import json
import random
import tempfile
import unittest
from itertools import combinations, product
from pathlib import Path

from study.g40.constraints.audit import HEADER, Whole, requests
from study.g40.constraints.history import (
    HERE,
    LAYERS,
    Target,
    Universe,
    exact,
    reconstruct,
)
from study.g40.constraints.solver import Layer


def cases():
    fixture = Path(__file__).parent / "fixtures/g40_constraints/cases.json"
    for name, rows in json.loads(fixture.read_text(encoding="ascii")).items():
        parent = {}
        targets = {}
        possible = []
        for k, p, low, bands in rows:
            parent[k] = p
            chosen = frozenset(low)
            legal = {chosen}
            for band in bands:
                for n in range(len(band) + 1):
                    legal.update(chosen.union(take) for take in combinations(band, n))
                chosen = chosen.union(band)
            targets[k] = Target(
                k,
                k,
                frozenset(low),
                chosen,
                tuple(enumerate(bands)),
                len(legal),
                "",
                "",
            )
            possible.append(legal)
        tree = Layer(targets, parent)
        above = {}
        for k, p in parent.items():
            above[k] = set() if p is None else above[p] | {p}
        # Enumerate actual combinations of intervals, and test every ancestor
        # pair and every disjoint pair directly, without the production solver.
        solutions = []
        for combo in product(*possible):
            assignment = dict(zip(parent, combo))
            if all(
                (
                    assignment[y] <= assignment[x]
                    if x in above[y]
                    else assignment[x].isdisjoint(assignment[y])
                )
                for x, y in combinations(parent, 2)
            ):
                solutions.append(assignment)
        yield name, tree, solutions


class LayerEnumeration(unittest.TestCase):
    def test_demands(self):
        rng = random.Random(4051)
        for name, frame, solutions in cases():
            with self.subTest(name=name):
                literals = [
                    (k, b, a) for k, b in frame.variables() for a in ("in", "out")
                ]
                masks = {
                    (k, b, a): {
                        i for i, m in enumerate(solutions) if (b in m[k]) == (a == "in")
                    }
                    for k, b, a in literals
                }
                self.assertTrue(all(masks.values()))
                bad = {
                    p
                    for p in combinations(literals, 2)
                    if masks[p[0]].isdisjoint(masks[p[1]])
                }
                if len(literals) <= 10:
                    sets = (
                        set(compress)
                        for size in range(len(literals) + 1)
                        for compress in combinations(literals, size)
                    )
                else:
                    sets = [set(p) for p in combinations(literals, 2)]
                    sets.extend(
                        set(rng.sample(literals, rng.randint(0, len(literals))))
                        for _ in range(300)
                    )
                for active in sets:
                    answer = frame.solve(active)
                    feasible = set(range(len(solutions)))
                    for req in active:
                        feasible &= masks[req]
                    self.assertEqual(
                        set(answer.conflicts), {p for p in bad if set(p) <= active}
                    )
                    self.assertEqual(bool(feasible), not answer.conflicts)
                    if not feasible:
                        self.assertFalse(answer.lower or answer.upper)
                        continue
                    cells = [solutions[i] for i in feasible]
                    self.assertIn(answer.lower, cells)
                    for k in frame.order:
                        self.assertEqual(
                            answer.lower[k],
                            set.intersection(*(set(c[k]) for c in cells)),
                        )
                        self.assertEqual(
                            answer.upper[k], set.union(*(set(c[k]) for c in cells))
                        )
                        self.assertIn(answer.upper[k], [c[k] for c in cells])

    def test_policies_defer_both_origins(self):
        _, frame, _ = next(cases())
        flags = {
            ("d", "z", "in"),
            ("a", "x", "out"),
            ("e", "x", "in"),
            ("c", "x", "out"),
        }
        policies = dict(frame.policies({"split": flags, "all": flags}))
        for scope in ("split", "all"):
            self.assertEqual(len(policies[scope].conflicts), 2)
            self.assertEqual(policies[scope + "_deferred"].active, {("c", "x", "out")})
            self.assertEqual(
                policies[scope + "_exclude"].active,
                {("a", "x", "out"), ("c", "x", "out")},
            )
        with self.assertRaisesRegex(ValueError, "invalid request"):
            frame.solve([("a", "absent", "in")])

    def test_strict_schema(self):
        _, frame, _ = next(cases())
        rows = [f"working\t{k}\t{b}\t1\t0\t1\t1" for k, b in frame.variables()]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "flags.tsv"

            def run(lines, shared):
                path.write_text(
                    "\t".join(HEADER) + "\n" + "\n".join(lines) + "\n", encoding="ascii"
                )
                return requests(path, "working", frame, shared)

            shared = {}
            self.assertEqual(len(run(rows, shared)["all"]), 2 * len(rows))
            for problem in [
                rows[:-1],
                rows + rows[:1],
                [rows[0][:-3] + "0\t1", *rows[1:]],
                [rows[0][:-1] + "0", *rows[1:]],
            ]:
                with self.assertRaises(ValueError):
                    run(problem, shared.copy())

    def test_partial_coverage_and_equal_edge(self):
        n = 3
        full = (1 << n) - 1
        # Three components may be outside, touched partly, or inside a raw edge.
        edges = [
            ("cut", hit, cap)
            for hit in range(full + 1)
            for cap in range(full + 1)
            if not cap & ~hit
        ]
        for a, b in combinations(edges, 2):
            for lo, hi in ((0, full), (2, full), (0, 3), (1, 4)):
                allowed = [
                    s
                    for s in range(full + 1)
                    if not lo & ~s
                    and not s & ~hi
                    and all(not s & ~cap or not hit & ~s for _, hit, cap in (a, b))
                ]
                self.assertEqual(
                    exact(lo, hi, [a, b]),
                    (len(allowed), min(allowed, default=0), max(allowed, default=0)),
                )


class History(unittest.TestCase):
    def test_direct_reconstruction(self):
        u = Universe(HERE.parents[1])
        self.assertEqual(
            (len(u.records), len(u.size), len(u.multi), len(u.blocks)),
            (22005, 21691, 58, 1364),
        )
        self.assertEqual(max(map(len, u.multi.values())), 19)
        for layer, want in zip(
            LAYERS, [(6241, 5370, 123, 113, 106729), (1081, 1656, 16, 14, 46004)]
        ):
            tree, targets, census, failures = reconstruct(u, layer)
            frame = Layer.project(tree, targets)
            self.assertEqual(
                (
                    census["kept", "one"],
                    census["kept", "many"],
                    census["kept", "none"],
                    len([f for f in failures if f[2]]),
                    sum(map(len, frame.choices.values())),
                ),
                want,
            )
            whole = Whole(u, tree, frame, layer)
            result = frame.solve([])
            self.assertEqual(
                whole.make(result.lower, result.upper, True)[0], whole.baseline
            )
            self.assertEqual(
                len(whole.make(result.lower, result.upper, False)[1]), want[0] + want[1]
            )


class Counterfactual(unittest.TestCase):
    def test_hyperedge_deletion(self):
        from study.g40.constraints.cuts import minimum

        fixture = Path(__file__).parent / "fixtures/g40_constraints/networks.json"
        for n, source, sink, arrows, edges in json.loads(
            fixture.read_text(encoding="ascii")
        ):
            choices = {}
            for mask in range(1 << n):
                take = frozenset(i for i in range(n) if mask >> i & 1)
                if not take.issuperset(source) or not take.isdisjoint(sink):
                    continue
                if any(i in take and j not in take for i, j in arrows):
                    continue
                choices[take] = {
                    str(j)
                    for j, e in enumerate(edges)
                    if take.intersection(e) and not take.issuperset(e)
                }
            hyper = {str(i): e for i, e in enumerate(edges)}
            for keep in [None, *hyper]:
                eligible = {x: f for x, f in choices.items() if keep not in f}
                answer = minimum(source, sink, arrows, hyper, keep)
                self.assertEqual(bool(eligible), answer is not None)
                if answer is None:
                    continue
                selected, cut, paths = answer
                self.assertEqual(set(cut), eligible[frozenset(selected)])
                self.assertEqual(len(cut), min(map(len, eligible.values())))
                self.assertEqual(len(paths), len(cut))
                used = set()
                for route in paths:
                    self.assertIn(route[0], source)
                    self.assertIn(route[-1], sink)
                    for x in route:
                        if isinstance(x, tuple) and x[1] == 0 and x[0] != keep:
                            self.assertNotIn(x[0], used)
                            used.add(x[0])

    def test_sources_and_frozen_controls(self):
        from study.g40.constraints.history import read
        from study.g40.constraints.storage import digest

        for name in ("zero", "cuts", "direct", "origins"):
            folder = HERE / name
            for r in read(folder / "manifest.tsv"):
                self.assertEqual(digest(folder / r["file"]), r["sha256"])
        rows = list(read(HERE / "direct/pairs.tsv"))
        self.assertEqual((len(rows), len({r["edge"] for r in rows})), (286, 68))
        self.assertTrue(
            all(
                r["registration_in"] == r["registration_out"] == "expanded"
                for r in rows
            )
        )
        conflicts = list(read(HERE / "origins/pairs.tsv.gz"))
        self.assertEqual(len(conflicts), 203)
        self.assertTrue(all(int(r["shared_records"]) > 0 for r in conflicts))

    def test_missing_unresolved_and_exact_half(self):
        from study.g40.constraints.provenance import decide

        self.assertEqual(decide([]), "missing")
        self.assertEqual(decide([(1, 0, 0, 0)]), "single")
        self.assertEqual(decide([(1, 0, 0, 1)] * 3), "mixed")
        self.assertEqual(decide([(1, 0, 0, 1), (0, 1, 0, 0), (0, 1, 0, 0)]), "mixed")
        self.assertEqual(decide([(0, 2, 0, 1), (0, 1, 0, 0), (0, 1, 0, 0)]), "B")

    def test_panel_strength_and_deferred_conflicts(self):
        from study.g41.constraints.audit import changes

        _, frame, _ = next(cases())
        weak = {("a", "x", "out")}
        strong = weak | {("d", "z", "in")}

        def policy(active):
            result = frame.solve(active)
            return {
                "split": result.active,
                "split_deferred": active - set().union(*result.conflicts),
                "pairs": result.conflicts,
            }

        lost = list(changes(policy(weak), policy(strong)))
        self.assertEqual(len(lost), 1)
        self.assertEqual(lost[0][:6], ("a", "x", "out", "d", "z", "in"))
        self.assertEqual(list(changes(policy(strong), policy(weak))), [])


class FollowUpSources(unittest.TestCase):
    def test_recorded_trigger_cells(self):
        from collections import Counter
        from fractions import Fraction

        from study.g40.constraints.history import read
        from study.g41.constraints.trigger import HERE, NUMERIC, score

        profiles = {r["profile"]: r for r in read(HERE / "triggers/profiles.tsv")}
        counts = {i: [] for i in profiles}
        for r in read(HERE / "triggers/counts.tsv.gz"):
            column = counts[r["profile"]]
            self.assertEqual(len(column), int(r["position"]))
            row = tuple(int(r[k]) for k in NUMERIC)
            self.assertEqual(sum(row[4:8]), sum(row[8:12]))
            column.append(row)
        for i, rows in counts.items():
            self.assertEqual(len(rows), 353)
            rec = profiles[i]
            self.assertEqual(
                score(rows, 4),
                tuple(rec[k] for k in ("n", "vote", "n0", "half0", "n1", "half1")),
            )
            self.assertEqual(
                score(rows, 8)[1::2],
                tuple(rec[k] for k in ("new_vote", "new_half0", "new_half1")),
            )
        crossed = [
            r for r in read(HERE / "triggers/thresholds.tsv") if int(r["crossed"])
        ]
        self.assertEqual(
            (len(crossed), sum(int(r["displaced"]) for r in crossed)), (4, 25)
        )
        for r in crossed:
            self.assertLessEqual(Fraction(r["old_floor"]), Fraction(1, 2))
            self.assertGreater(Fraction(r["new_floor"]), Fraction(1, 2))
        changes = Counter()
        for r in read(HERE / "witnesses/quartets.tsv"):
            for prefix in ("old", "new"):
                values = [int(r[prefix + "_" + d]) for d in "ABC"]
                self.assertEqual(sorted(values)[1], max(values))
                direction = (
                    "U"
                    if min(values) == max(values)
                    else "ABC"[values.index(min(values))]
                )
                self.assertEqual(r[prefix], direction)
            if r["old"] != r["new"]:
                self.assertEqual((r["old"], r["new"]), ("U", "B"))
                changes[r["profile"]] += 1
        self.assertEqual(
            changes, {r["profile"]: int(r["gained_quartets"]) for r in crossed}
        )
