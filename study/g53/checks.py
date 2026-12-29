"""G53 original-integer identities and retrospective overlap with older comparison matrices."""

import argparse
from collections import defaultdict
from itertools import product
from math import isclose
from pathlib import Path

from study.g50.independent.sole import CELL, two_runs
from tibo.benchmark import deliver
from tibo.sister_challenge import PRIMARY, RESULTS, ledger
from tibo.sister_challenge_counts import COUNTS, HOME, KEY, W, Y
from tibo.systematics import ROOT, dump, ensure, rows

CHECKS = HOME / "checks"
HISTORY = ROOT / "study/g27"
POLICIES = {
    "full": ("kew4", "all"),
    "unit": ("nuclear", "same_unit"),
    "runs": ("nuclear", "literal_runs"),
}


def identity(trees, primary, part):
    loci, tips, (units, base), _ = two_runs(trees)
    x = {int(r["z24"]) for r in part if r["role"] == "X" and r["z24"]}
    cols = [j for j, u in enumerate(units) if tips[u] in x]
    ensure(len(cols) == len(x) == 31, "X projection")
    for i, (name, r) in enumerate(zip(loci, primary, strict=True)):
        ensure(r["locus"] == name and int(r["position"]) == i, "same marker")
        nx, ny, nz, nw, A, B, C, U = (
            int(r[k]) for k in ["nx", "ny", "nz", "nw", "A", "B", "C", "U"]
        )
        tally = [0] * 4
        seen = 0
        for j in cols:
            l, right, e, c, *v = CELL.unpack_from(base[1], (i * len(units) + j) * CELL.size)
            ensure((l + e, right, c) == (nx + ny, nz, nw), "G50 arm size")
            seen += e
            tally = [a + b for a, b in zip(tally, v, strict=True)]
        a, b, c, u = tally
        other = a - C, b - A, c - B, u - U
        ensure(
            seen == nx
            and min(other) >= 0
            and c - a == B - C
            and other[1] % 2 == other[3] % 2 == 0
            and sum(other) == nx * (nx - 1) * nz * nw,
            "G50 cancellation",
        )
        yield {
            "position": i,
            "locus": name,
            "nx": nx,
            "IA": a,
            "IB": b,
            "IC": c,
            "IU": u,
            "extra_A": other[0],
            "extra_B": other[1],
            "extra_C": other[2],
            "extra_U": other[3],
            "IC_minus_IA": c - a,
            "B_minus_C": B - C,
        }


def overlap(part):
    """Match entire leaf sets, including the exterior. Sizes are only a prefilter."""
    zones = {}
    candidates = defaultdict(dict)
    sizes = set()
    for scope, pair in POLICIES.items():
        sets = defaultdict(set)
        for r in part:
            if scope == "unit" and not r["z24"] or scope == "runs" and not int(r["runs"]):
                continue
            sets[r["role"]].add(int(r["kew"]))
        zones[pair] = set().union(*sets.values())
        sets["all"] = sets["y0"] | sets["y1"] | sets["y2"]
        sets["D"] = sets["D0"] | sets["Dr"]
        for y, w in product(Y, W):
            components = tuple(frozenset(sets[k]) for k in ("X", y, "Z", w))
            sizes.add(tuple(sorted(map(len, components))))
            candidates[pair][frozenset(components)] = (scope, y, w, components)
    for era in ("g23", "g24", "g25"):
        path = HISTORY / era / "inputs"
        lookup = {}
        for r in rows(path / "comparisons.tsv.gz"):
            pair = (r["peer"], r["policy"])
            if pair in zones and tuple(sorted(int(r[k]) for k in "xzyd")) in sizes:
                lookup[r["test"]] = (pair, r)

        def parse(s):
            return frozenset(int(x) for x in s.split(",") if x)

        for r in rows(path / "matrix.tsv.gz"):
            if r["test"] not in lookup:
                continue
            pair, old = lookup[r["test"]]
            first = tuple(parse(r[k]) for k in "xzy")
            last = parse(r["d"] if era == "g25" else r["exclude"])
            if r.get("mode", "exclude") == "exclude":
                last = frozenset(zones[pair].difference(*first, last))
            oldsets = (*first, last)
            ensure(tuple(map(len, oldsets)) == tuple(int(old[k]) for k in "xzyd"), "legacy scope")
            match = candidates[pair].get(frozenset(oldsets))
            if match:
                scope, y, w, newsets = match
                yield {
                    "era": era,
                    "test": r["test"],
                    "scope": scope,
                    "y": y,
                    "outer": w,
                    "xzyd": "".join("XYZW"[newsets.index(q)] for q in oldsets),
                }


def old_scores(matches, series):
    """Compare prior G31 margins, grades and pooled integers for identical leaf partitions."""
    relevant = {r["test"]: r for r in matches if r["era"] == "g25"}

    def evidence():
        for r in rows(HISTORY / "g25/results/evidence.tsv.gz"):
            if r["profile"] == "main" and r["test"] in relevant:
                yield {**r, "window": "F" if relevant[r["test"]]["scope"] == "full" else "M25"}
        yield from rows(ROOT / "study/g31/counts/panels.tsv.gz")

    seen = 0
    for r in evidence():
        t = r["test"]
        if t not in relevant or r["window"] not in ("M", "N", "F", "M25"):
            continue
        m = relevant[t]
        ensure(m["xzyd"] == "XYZW", "permuted older problem")
        scope = m["scope"]
        if r["window"] in ("M", "M25"):
            scope = "paired_runs" if scope == "runs" else "paired"
        k = ("loci" if r["side"] == "left" else "z24-loci", scope, m["y"], m["outer"])
        fresh, grades = series[k]
        for d, s in zip("ABCU", ("xz", "xy", "yz", "unresolved"), strict=True):
            ensure(int(r["count_" + s]) == sum(int(x[d]) for x in fresh), "old integer total")
            ensure(isclose(float(r[s]), float(grades["mean_" + d]), rel_tol=1e-12), "old margins")
            if d != "U":
                ensure(
                    isclose(float(r["min_" + s]), float(grades["min_" + d]), rel_tol=1e-12),
                    "old minimum",
                )
        ensure(
            int(r["usable"]) == int(grades["n"])
            and r["vote"] == r["half0"] == r["half1"] == "xy"
            and grades["vote"] == "B",
            "old decision",
        )
        if r["window"] in ("F", "M25"):
            seen += 1
            continue
        yield {
            "test": t,
            "window": r["window"],
            "side": r["side"],
            **dict(zip(KEY, k, strict=True)),
            "n": r["usable"],
            "old_xy": r["xy"],
            "new_B": grades["mean_B"],
        }
    ensure(seen == 5, "G25 panel references")


def run(trees, out=None):
    part = list(rows(COUNTS / "partition.tsv.gz"))
    scores = {
        tuple(r[k] for k in KEY): r
        for r in rows(RESULTS / "details.tsv.gz")
        if r["subset"] == "all"
    }
    series = {k: (group, scores[k]) for k, group in ledger()}
    same = list(identity(trees, series[PRIMARY][0], part))
    prior = list(overlap(part))
    reviewed = list(old_scores(prior, series))
    ensure(
        len(same) == 353 and any(tuple(r[k] for k in KEY) == PRIMARY for r in reviewed),
        "missing primary audit",
    )
    return deliver(
        out or CHECKS,
        {
            "identity": same,
            "overlap": prior,
            "g31": reviewed,
            "summary.json": dump(
                {
                    "markers": len(same),
                    "legacy_set_matches": len(prior),
                    "g31_comparisons": len(reviewed),
                }
            ),
        },
        out is None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
