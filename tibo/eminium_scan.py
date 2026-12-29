"""G63. Check every exterior deletion by exact integers and retain all changed verdicts."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import lcm
from pathlib import Path

from .benchmark import deliver
from .eminium_comparison import POLICIES, RESULTS, read
from .eminium_contrasts import SIDES
from .eminium_old import COLORS, COUNT, HOME, VERSION, X, Y
from .eminium_outside import OUTSIDE
from .optional_scores import HALVES
from .systematics import dump, ensure

SCAN = HOME / "scan"


def partition(folder, counts):
    tips = {
        int(r["tip"]): int(r["corrected"])
        for r in read(counts, "mapping")
        if r["type"] == "literal" and int(r["tip"]) not in X | Y
    }
    groups = defaultdict(list)
    for row in read(folder, "partition"):
        j = int(row["position"])
        pairs = tuple(tuple(map(int, s.split("/"))) for s in row["pairs"].split(","))
        ids = tuple(map(int, row["tips"].split(",")))
        word = row["word"]
        ensure(
            len(word) == 2 * len(pairs)
            and set(word) <= set(COLORS)
            and len(ids) == int(row["d"])
            and set(ids) <= tips.keys(),
            "bad exterior trace",
        )
        groups[j].append((pairs, word, ids))
    for blocks in groups.values():
        union = {i for _, _, ids in blocks for i in ids}
        ensure(
            len({p for p, _, _ in blocks}) == 1 and len(union) == sum(len(v) for p, w, v in blocks),
            "overlap in exterior",
        )
    return tips, groups


def points(tips, groups, drop):
    """Each row contains one observation with its contributions before and after dropping one tip."""
    for j, blocks in sorted(groups.items()):
        pairs = blocks[0][0]
        positions = [i for i, pair in enumerate(pairs) if drop not in pair]
        if not positions:
            continue
        freq = Counter()
        index = {}
        for _, word, group in blocks:
            vector = tuple(
                sum(word[2 * i + h] == code for i in positions) for h in range(2) for code in COLORS
            )
            for u in group:
                if u in tips:
                    freq[vector] += 1
                    index[u] = vector
        ensure(len(index) > 1, "a D deletion may lose a whole locus, use full grading")
        den = len(positions) * len(index)
        counts = tuple(sum(n * vec[q] for vec, n in freq.items()) for q in range(8))
        ensure(sum(counts[:4]) == sum(counts[4:]) == den, "not a full product")
        yield j, den, len(positions), counts, index


def verdict(ns, denominator, n):
    if n < 2:
        return "single" if n else "missing"
    wins = [
        x for x, r in zip(COLORS, ns, strict=True) if x != "U" and 2 * r > denominator * (n - 1)
    ]
    ensure(len(wins) <= 1, "nonexclusive directions")
    return wins[0] if wins else "mixed"


def scan(points, tips):
    """Use a common multiple once for each policy. The largest share determines the LOO bound."""
    scale = lcm(*(z for _, n, k, _, _ in points for z in (n, n - k)))
    converted = []
    for j, n, k, counts, index in points:
        after = {
            vec: tuple((x - y) * (scale // (n - k)) for x, y in zip(counts, vec, strict=True))
            for vec in set(index.values())
        }
        before = tuple(x * (scale // n) for x in counts)
        converted.append((j, before, {u: after[v] for u, v in index.items()}))
    for u in (0, *sorted(tips)):
        rows = []
        appeared = 0
        altered = 0
        for j, old, options in converted:
            new = options.get(u, old)
            if u in options:
                appeared |= 1 << j
            if old != new:
                altered |= 1 << j
            rows.append((j, new))
        bounds = {}
        for slot, part in enumerate(HALVES):
            keep = [v for j, v in rows if not slot or j % 2 == slot - 1]
            n = len(keep)
            ensure(n >= 2, "insufficient per-half coverage")
            lower = tuple(sum(c) - max(c) for c in zip(*keep, strict=True))
            for h, tree in enumerate(SIDES):
                lows = lower[4 * h : 4 * h + 4]
                bounds[tree, part] = (n, verdict(lows, scale, n), lows)
        yield u, appeared, altered, scale, bounds


def calculate(counts=COUNT, folder=OUTSIDE, results=RESULTS):
    outer, groups = partition(folder, counts)
    out = defaultdict(list)
    original = {
        (r["policy"], int(r["drop"]), r["tree"], r["part"]): r
        for r in read(results, "details")
        if r["view"] == "paired" and r["scope"] == "literal" and r["drop"] in ("0", "232")
    }
    for mode, drop in product(POLICIES, (0, 232)):
        core = {i for i, flag in outer.items() if mode == "all" or not flag}
        data = list(points(core, groups, drop))
        meta = dict(policy=mode, drop=drop)
        for j, n, m, vec, idx in data:
            out["coverage"].append(
                meta | dict(position=j, pairs=m, d=len(idx), quartets=n, after=n - m)
            )
        histogram = defaultdict(Counter)
        extremes = {}
        for u, seen, moved, scale, st in scan(data, core):
            if u == 0:
                baseline = st
                for (tree, part), (n, w, v) in st.items():
                    ref = original.pop((mode, drop, tree, part))
                    ensure(
                        ref["vote"] == w
                        and int(ref["n"]) == n
                        and all(
                            str(Fraction(q, (n - 1) * scale)) == ref["min_" + code]
                            for q, code in zip(v, COLORS, strict=True)
                        ),
                        "wrong baseline exterior",
                    )
                continue
            item = meta | dict(
                tip=u,
                n=seen.bit_count(),
                positions=f"{seen:x}",
                altered=moved.bit_count(),
                changes=f"{moved:x}",
            )
            for (tree, part), (n, w, v) in st.items():
                item[tree + "_" + part] = w
                before = baseline[tree, part][1]
                histogram[tree, part, before][w] += 1
                for code, value in zip(COLORS, v, strict=True):
                    slot = tree, part, code
                    if slot not in extremes:
                        extremes[slot] = [n, value, u, 1, value, u, 1]
                        continue
                    row = extremes[slot]
                    ensure(row[0] == n, "different denominators")
                    for j, better in ((1, value < row[1]), (4, value > row[4])):
                        if better:
                            row[j : j + 3] = [value, u, 1]
                        elif value == row[j]:
                            row[j + 2] += 1
            out["trials"].append(
                item | dict(changed=int(any(st[k][1] != baseline[k][1] for k in st)))
            )
        for (tree, part, before), hist in sorted(histogram.items()):
            ensure(sum(hist.values()) == len(core), "incomplete domain")
            out["grades"].append(
                meta
                | dict(
                    tree=tree,
                    part=part,
                    before=before,
                    refs=len(core),
                    changed=len(core) - hist[before],
                    **{c: hist[c] for c in ("A", "B", "C", "mixed")},
                )
            )
        for (tree, part, code), (n, low, x, m, high, y, k) in sorted(extremes.items()):
            den = (n - 1) * scale
            out["extremes"].append(
                meta
                | dict(
                    tree=tree,
                    part=part,
                    direction=code,
                    n=n,
                    before=str(Fraction(baseline[tree, part][2][COLORS.index(code)], den)),
                    low=str(Fraction(low, den)),
                    low_tip=x,
                    low_count=m,
                    high=str(Fraction(high, den)),
                    high_tip=y,
                    high_count=k,
                )
            )
    ensure(not original, "unvisited primary positions")
    return dict(out) | {
        "summary.json": dump(
            dict(
                version=VERSION,
                rows={k: len(v) for k, v in out.items()},
                altered=sum(r["changed"] for r in out["trials"]),
            )
        )
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--outside", type=Path, default=OUTSIDE)
    p.add_argument("--results", type=Path, default=RESULTS)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or SCAN, calculate(a.counts, a.outside, a.results), not a.out))
