"""Recalculate pooled and equal-locus diagnostics from the released integer tables."""

import argparse
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from broad import COLS, HOME, ORDER, TOTAL, records, require, save, setup


def check_paths(keys):
    expected = set(keys) | {TOTAL}
    path = defaultdict(list)
    for x in records(HOME / "path.tsv.gz"):
        g = x["gene"]
        sizes = list(map(int, x["branch_sizes"].split(",")))
        require(
            int(x["position"]) == len(path[g]) + 1
            and sum(sizes) == int(x["visible"])
            and len(sizes) == int(x["branches"])
            and min(sizes) > 0,
            "path",
        )
        path[g].append(sizes)
    require(expected == path.keys(), "path genes")
    se = {}
    for r in records(HOME / "se.tsv"):
        g, k = r["gene"], r["scope"]
        n, p, a, b, u = map(
            int, (r["visible"], r["pairs"], r["together"], r["split"], r["unresolved"])
        )
        require(p == a + b + u and min(a, b, u) >= 0 and (g, k) not in se, "S/E totals")
        if k == "all":
            grouped = path[g]
            require(sum(map(sum, grouped)) == n and math.comb(n, 2) == p, "pair count")
            require(sum(math.comb(sum(x), 2) for x in grouped) == a + u, "attachment")
            require(
                sum(math.comb(y, 2) for x in grouped for y in x) == a, "side branch"
            )
        else:
            i, j = int(r["first"]), int(r["second"])
            require(
                i * j == p
                and i + j == n
                and int(r["s_first"]) + int(r["s_second"]) == b,
                "S/E local",
            )
        se[g, k] = p
    require(len(se) == 3 * len(expected), "S/E scope")
    return se


def verdict(arr):
    n = len(arr)
    if not n:
        return "missing"
    if n == 1:
        return "one"
    # The largest per-locus share is the worst possible single deletion.
    for j, name in enumerate(ORDER[:3]):
        votes = [row[j] for row in arr]
        if 2 * (sum(votes) - max(votes)) > n - 1:
            return name
    return "undecided"


def report(rows):
    n = len(rows)
    t = sum(sum(m) for m in rows)
    pooled = [sum(m[i] for m in rows) for i in range(16)]
    changed = sum(1 for m in rows if sum(m) != sum(m[::5]))
    stay = sum(pooled[::5])
    to_u = sum(pooled[3:12:4])
    from_u = sum(pooled[12:15])
    switch = t - stay - to_u - from_u
    equal = [[Fraction(z, sum(m)) for z in m] for m in rows]
    diff = sum(1 - sum(m[::5]) for m in equal) / n if n else ""
    share = [[sum(r[i : i + 4]) for i in range(0, 16, 4)] for r in equal]
    after = [[sum(r[i::4]) for i in range(4)] for r in equal]
    means = (
        [sum(v) / n for side in [share, after] for v in zip(*side)] if n else [""] * 8
    )
    return [
        n,
        t,
        changed,
        stay,
        switch,
        to_u,
        from_u,
        verdict(share),
        verdict(after),
        diff,
        *means,
    ]


def audit(root, build):
    _, _, genes = setup(root)
    se = check_paths(genes)
    order = {
        r["gene"]: i for i, r in enumerate(records(root / "study/maundia/loci.tsv"), 1)
    }
    allrows = defaultdict(dict)
    seen = set()
    for r in records(HOME / "transitions.tsv"):
        n, k, g = r["node"], r["comparison"], r["gene"]
        first, second, focus, d, t = (
            int(r[f]) for f in ("first", "second", "focus", "d", "triples")
        )
        m = [int(r[c]) for c in COLS]
        require(
            (n, k, g) not in seen
            and first * second * focus * d == t == sum(m)
            and min(m) >= 0,
            "matrix",
        )
        seen.add((n, k, g))
        if k.startswith("S_E"):
            require(focus == 1 and first * second == se[g, n], "local pair coverage")
        if g == TOTAL:
            require(k.startswith("S_E") and m[0] == t and t > 0, "summary tree")
        else:
            allrows[n, k][g] = m
    require(len(allrows) == 6 and len(seen) == 400, "matrix count")
    headings = [
        "node",
        "comparison",
        "part",
        "loci",
        "triples",
        "changed_loci",
        "unchanged",
        "switched",
        "resolved_to_u",
        "u_to_resolved",
        "from_call",
        "to_call",
        "mean_change",
    ] + [a + "_" + b for a in ("from", "to") for b in ORDER]
    table = [headings]
    for (n, k), mat in sorted(allrows.items()):
        require(mat.keys() == genes.keys(), "gene scope")
        for part in ["all", "odd", "even"]:
            selected = [
                m
                for g, m in mat.items()
                if sum(m) > 0
                and (part == "all" or (order[g] % 2 == 1) == (part == "odd"))
            ]
            table.append([n, k, part, *report(selected)])
    save("summary.tsv", table, build)
    print("All 400 matrices, 201 direct counts and 18 summaries checked")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--build", action="store_true")
    a = p.parse_args()
    audit(a.root, a.build)
