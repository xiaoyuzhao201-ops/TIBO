"""Independent check: insert labeled leaves, recognize clades, and propagate depth counts."""

import csv
from collections import Counter, defaultdict
from functools import lru_cache
from math import prod
from pathlib import Path

HERE = Path(__file__).parent / "results"
LOW = "i10-n00114"
NEG = "i10-n00124"
UP = "i10-n00092"
UPPER = (
    LOW,
    "i10-n00101",
    "tbu857cb71ee9bc11cea8b1",
    "tbuc596ab43cf23829a536d",
    "tbu5e59939b3b621540a4e7",
    "tbuc985947af1fd7e8e7b8a",
    "tbuaf1d89e41bcf4de3f6fe",
    "tbubd434016f2cfa44c8841",
)


def read(name):
    with (HERE / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def insert(t, x):
    yield t, x
    if isinstance(t, tuple):
        a, b = t
        for v in insert(a, x):
            yield v, b
        for v in insert(b, x):
            yield a, v


def generate(labels):
    if len(labels) == 1:
        yield labels[0]
    else:
        for t in generate(labels[:-1]):
            yield from insert(t, labels[-1])


def clades(t, out):
    if not isinstance(t, tuple):
        return {t}
    a, b = t
    s = clades(a, out) | clades(b, out)
    out.append(s)
    return s


def shown(triple, sets):
    x, y, z = triple
    return any(x in c and y in c and z not in c for c in sets)


@lru_cache(None)
def depths(rules):
    labels = sorted({NEG} | {x for row in rules for x in row})
    counts = Counter()
    for t in generate(labels):
        sets = []
        clades(t, sets)
        if all(shown(row, sets) for row in rules):
            counts[sum(NEG in c for c in sets)] += 1
    for n in range(len(labels), 11):
        # 2n-1 insertion points, exactly d+1 along negative tip through root.
        new = Counter()
        for d, k in counts.items():
            new[d + 1] += k * (d + 1)
            new[d] += k * (2 * n - 2 - d)
        counts = new
    return counts[1], counts[2], sum(k for d, k in counts.items() if d > 2)


@lru_cache(8192)
def score(t, d):
    # For each parent state store the minimum cost and set of possible gains.
    if t == LOW:
        return ((1, {1}) if d == 1 else (2, {1, 2} if d == 2 else {1})), (1, {0})
    if not isinstance(t, tuple):
        v = int(t not in UPPER[2:4])
        return (v, {v}), (1 - v, {0})
    a, b = (score(i, d) for i in t)
    out = []
    for parent in (0, 1):
        cost = [a[v][0] + b[v][0] + int(parent != v) for v in (0, 1)]
        m = min(cost)
        g = {
            x + y + int(v > parent)
            for v in (0, 1)
            if cost[v] == m
            for x in a[v][1]
            for y in b[v][1]
        }
        out.append((m, g))
    return tuple(out)


def projected(case, raw):
    tag, _, choices = case.partition(".")
    src, _, only = tag.partition("_")
    mapping = dict(pair.split("=") for pair in choices.split(",") if pair)
    out = defaultdict(set)
    for r in raw:
        if src not in (r["source"], "joint") or (only and only != r["node"]):
            continue
        if any(
            r["sample_" + a] in mapping and mapping[r["sample_" + a]] != r["unit_" + a]
            for a in "xyz"
        ):
            continue
        out[r["node"]].add(tuple(r["child_" + a] for a in "xyz"))
    return frozenset(out[UP]), frozenset(out[LOW])


def census(domains):
    hist = defaultdict(Counter)
    for t in generate(UPPER):
        sets = []
        clades(t, sets)
        allowed = [q for q in domains if all(shown(r, sets) for r in q)]
        for d in (1, 2, 3):
            (m, g), _ = score(t, d)
            key = (m + 1, "|".join(f"0,{x + 1},{m - x}" for x in sorted(g)))
            for q in allowed:
                hist[q, d][key] += 1
    return hist


def main():
    rows = read("spectrum.tsv")
    raw = read("triples.tsv")
    cases = {r["case"]: projected(r["case"], raw) for r in read("summary.tsv")}
    hist = census({a for a, b in cases.values()})
    for r in rows:
        a, b = cases[r["case"]]
        key = int(r["score"]), r["optima"]
        n = sum(k * hist[a, d][key] for d, k in enumerate(depths(b), 1))
        if n != int(r["local_pairs"]):
            raise ValueError((r, n))
    print("verified", len(cases), len(rows), prod(range(1, 14, 2)))


if __name__ == "__main__":
    main()
