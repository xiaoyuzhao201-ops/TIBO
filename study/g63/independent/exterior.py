"""G63 outer deletions by rational perturbations of published per-locus marginals."""

import argparse
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from study.g63.independent.check import (
    COUNT,
    INNER,
    RESULT,
    SISTER,
    V,
    check,
    index,
    table,
)

OUT = HERE.parent / "outside"
SCAN = HERE.parent / "scan"
HALVES = ("all", "even", "odd")
TREES = ("kew", "z24")


def effects(registry, trace, original, group, drop, coverage):
    """For a site, if the selected leaf contributes x_i of m tests,
    the change in its observed fraction f_i is (m*f_i - x_i)/(d-m).
    A leaf outside this site has no effect at all.
    """
    blocks = defaultdict(list)
    for row in trace:
        pos = int(row["position"])
        indices = [
            i for i, pair in enumerate(row["pairs"].split(",")) if drop not in pair.split("/")
        ]
        if not indices:
            continue
        block = registry.intersection(map(int, row["tips"].split(",")))
        letters = ["".join(row["word"][i * 2 + h] for i in indices) for h in [0, 1]]
        terms = tuple(s.count(v) for s in letters for v in V)
        blocks[pos].append((block, terms))
    seen = defaultdict(set)
    altered = defaultdict(dict)
    basis = {}
    for j, parts in blocks.items():
        hist = [original[group, "paired", "literal", drop, t, str(j)] for t in TREES]
        raw = tuple(int(h[z]) for h in hist for z in V)
        den = sum(raw[:4])
        m = sum(parts[0][1][:4])
        d = sum(len(s) for s, k in parts)
        observed = coverage.pop((group, drop, str(j)))
        check(
            [int(observed[z]) for z in ("pairs", "d", "quartets", "after")] == [m, d, den, den - m]
            and den == d * m
            and den > m,
            "wrong denominator",
        )
        check(
            all(sum(len(s) * k[i] for s, k in parts) == r for i, r in enumerate(raw)),
            "wrong original marginals",
        )
        default = basis[j] = tuple(Fraction(r, den) for r in raw)
        for members, counts in parts:
            shift = tuple((v * m - k) / (den - m) for v, k in zip(default, counts, strict=True))
            for member in members:
                seen[member].add(j)
                if any(shift):
                    altered[member][j] = shift
    return basis, seen, altered


def panel(base, delta, idx):
    """Track sum and largest remaining term for each direction."""
    seq = sorted(idx)
    n = len(seq)
    raw = sum((base[j] for j in seq), Fraction())
    order = sorted(seq, key=base.get, reverse=True)

    def score(changes):
        c = {j: changes[j] for j in changes if j in idx}
        total = raw + sum(c.values())
        largest = next((base[j] for j in order if j not in c), Fraction())
        for j, inc in c.items():
            largest = max(largest, base[j] + inc)
        return (total - largest) / (n - 1)

    return {u: score(vals) for u, vals in delta.items()}


def verify(counts=COUNT, outside=OUT, results=RESULT, scan=SCAN):
    labels = {
        int(r["tip"]): int(r["corrected"])
        for r in table(counts, "mapping")
        if r["type"] == "literal" and int(r["tip"]) not in INNER | SISTER
    }
    trace = table(outside, "partition")
    original = index(results, "sites", "policy view scope drop tree position")
    coverage = index(scan, "coverage", "policy drop position")
    grades = index(scan, "grades", "policy drop tree part")
    comparisons = index(scan, "trials", "policy drop tip")
    ranges = index(scan, "extremes", "policy drop tree part direction")
    tot = len(comparisons), len(ranges)
    for group, drop in product(("all", "omit"), ("0", "232")):
        registry = {i for i in labels if group == "all" or not labels[i]}
        basis, seen, altered = effects(registry, trace, original, group, drop, coverage)
        rows = {i: comparisons.pop((group, drop, str(i))) for i in registry}
        changed = set()
        for i, record in rows.items():
            for field, size, values in (
                ("positions", "n", seen[i]),
                ("changes", "altered", altered[i]),
            ):
                check(
                    int(record[size]) == len(values)
                    and int(record[field], 16) == sum(2**j for j in values),
                    "different affected sets",
                )
        for h, t in enumerate(TREES):
            for part, k in zip(HALVES, (None, 0, 1), strict=True):
                ids = {j for j in basis if k is None or j % 2 == k}
                axes = {}
                key = group, drop, t, part
                for q, color in enumerate(V):
                    z = 4 * h + q
                    base = {j: vals[z] for j, vals in basis.items()}
                    diff = {
                        u: {j: terms[z] for j, terms in altered[u].items() if terms[z]}
                        for u in registry | {0}
                    }
                    lo = panel(base, diff, ids)
                    axes[color] = lo
                    row = ranges.pop((*key, color))
                    check(
                        Fraction(row["before"]) == lo[0] and int(row["n"]) == len(ids),
                        "different reference bound",
                    )
                    for kind, op in (("low", min), ("high", max)):
                        endpoint = op(lo[u] for u in registry)
                        match = [u for u in registry if lo[u] == endpoint]
                        check(
                            Fraction(row[kind]) == endpoint
                            and int(row[kind + "_tip"]) == min(match)
                            and int(row[kind + "_count"]) == len(match),
                            "wrong extreme",
                        )

                def vote(i):
                    w = [q for q in "ABC" if axes[q][i] > Fraction(1, 2)]
                    check(len(w) <= 1, "inconsistent majority")
                    return w[0] if w else "mixed"

                baseline = vote(0)
                actual = Counter()
                for i, r in rows.items():
                    sign = vote(i)
                    actual[sign] += 1
                    if sign != baseline:
                        changed.add(i)
                    check(r[t + "_" + part] == sign, "wrong single-outer vote")
                report = grades.pop(key)
                check(
                    report["before"] == baseline
                    and int(report["refs"]) == len(rows)
                    and int(report["changed"]) == len(rows) - actual[baseline]
                    and all(int(report[q]) == actual[q] for q in ("A", "B", "C", "mixed")),
                    "wrong histogram",
                )
        check({u for u, r in rows.items() if r["changed"] == "1"} == changed, "omitted changes")
        print(group, drop, len(registry), len(changed), flush=True)
    check(not (coverage or comparisons or ranges or grades), "unused trials")
    print("Matched individual exterior trials and exact extrema", tot)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--results", type=Path, default=RESULT)
    p.add_argument("--outside", type=Path, default=OUT)
    p.add_argument("--scan", type=Path, default=SCAN)
    a = p.parse_args()
    verify(a.counts, a.outside, a.results, a.scan)
