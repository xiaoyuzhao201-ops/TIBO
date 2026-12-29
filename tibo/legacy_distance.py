"""G76. Exact paired exterior sensitivity, keeping uncovered layers visible."""

import argparse
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_distance_counts import BASE, HOME
from .legacy_outer import KEY
from .systematics import ensure, rows, tsv


def assess(data, size):
    n = len(data)
    ans = {"n": n, "n0": sum(i % 2 == 0 for i in data)}
    ans["n1"] = n - ans["n0"]
    scale = lcm(*(v[0] for v in data.values()))
    totals = [[0] * 6 for _ in range(2)]
    maxima = [[0] * 6 for _ in range(2)]
    for i, (den, *counts) in data.items():
        weight = scale // den
        acc, best = totals[i % 2], maxima[i % 2]
        for j, x in enumerate(counts):
            value = x * weight
            acc[j] += value
            best[j] = max(best[j], value)
    for start, name in ((0, "K"), (3, "Z")):
        for k, letter in enumerate("ABC", start):
            a, b = totals[0][k], totals[1][k]
            x, y = maxima[0][k], maxima[1][k]
            val = (
                min(
                    Fraction(a - x, scale * (ans["n0"] - 1)),
                    Fraction(b - y, scale * (ans["n1"] - 1)),
                    Fraction(a + b - max(x, y), scale * (n - 1)),
                )
                if min(ans["n0"], ans["n1"]) >= 2
                else None
            )
            ans[name + "_" + letter] = str(val) if val is not None else ""
        candidates = [
            d
            for d in "ABC"
            if ans[name + "_" + d] and Fraction(ans[name + "_" + d]) > Fraction(1, 2)
        ]
        ans[name] = (
            candidates[0]
            if candidates
            else (
                "no_registration"
                if not size
                else "unobserved"
                if not n
                else "insufficient"
                if min(ans["n0"], ans["n1"]) < 2
                else "unresolved"
            )
        )
    ensure(size or not n, "unregistered exposure")
    return ans


def merged(a, b):
    return {
        i: tuple(
            x + y for x, y in zip(a.get(i, (0,) * 7), b.get(i, (0,) * 7), strict=True)
        )
        for i in a.keys() | b.keys()
    }


def assemble():
    groups = defaultdict(list)
    for r in rows(source(HOME / "counts", "layers.tsv")):
        groups[r["version"], r["node"]].append(r)
    layers = {}
    for r in rows(source(HOME / "counts", "observed.tsv.gz")):
        k = tuple(r[c] for c in KEY)
        if k not in layers:
            layers[k] = [{} for _ in groups[k[0], k[2]]]
        for cell, raw in zip(layers[k], r["counts"].split(";"), strict=True):
            if raw == "-":
                continue
            q = tuple(map(int, raw.split(",")))
            cell[int(r["position"])] = (
                sum(q),
                *(sum(q[j : j + 4]) for j in (0, 4, 8)),
                *(sum(q[j::4]) for j in range(3)),
            )
    expect = {
        tuple(r[c] for c in KEY): r
        for r in rows(source(BASE / "results", "summary.tsv"))
        if r["window"] == "own"
    }
    profiles, summary = [], []
    for k, seq in sorted(layers.items()):
        key = dict(zip(KEY, k, strict=True))
        full = {}
        for one in seq:
            full = merged(full, one)
        n = 0
        sizes = groups[k[0], k[2]]
        total = sum(int(r["size"]) for r in sizes)
        near = {}
        history = []
        for one, r in zip(seq, sizes, strict=True):
            n += int(r["size"])
            near = merged(near, one)
            ans = key | {
                "step": r["step"],
                "sister": r["sister"],
                "size": r["size"],
                "cumulative": n,
            }
            for window, values, extent in (
                ("shell", one, int(r["size"])),
                ("near", near, n),
                ("scope", {i: full[i] for i in near}, n),
            ):
                grade = assess(values, extent)
                ans.update({window + "_" + w: v for w, v in grade.items()})
            history.append(ans)
        ref = expect.pop(k)
        ensure(
            n == total
            and len(full) == int(ref["O_n"])
            and ref["K_O"] == ans["near_K"] == "C" == ref["Z_O"] == ans["near_Z"],
            "G73 mismatch",
        )

        def first(test, history=history):
            return next((a["step"] for a in history if test(a)), "")

        def passed(a, w="near"):
            return a[w + "_K"] == a[w + "_Z"] == "C"

        j = first(passed)
        last = max((int(a["step"]) for a in history if not passed(a)), default=0)
        summary.append(
            key
            | {
                "steps": len(seq),
                "D": total,
                "first_registered": first(lambda a: int(a["size"])),
                "first_measured": first(lambda a: a["near_n"]),
                "first_adequate": first(lambda a: min(a["near_n0"], a["near_n1"]) >= 2),
                "first_C": j,
                "stable_C": last + 1,
                "lost_after_C": sum(
                    not passed(a) and int(a["step"]) > int(j) for a in history
                ),
                "first_scope_C": first(lambda a: passed(a, "scope")),
            }
        )
        profiles.extend(history)
    ensure(not expect, "missing G73 condition")
    return {"profiles": profiles, "summary.tsv": tsv(summary)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
