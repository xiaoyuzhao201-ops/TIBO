"""Independent G91 check by G40 propagation, then node-local stage tests."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read
from study.g40.constraints.solver import admissible

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "g91/results"


def main():
    assert __debug__
    u = Universe(ROOT)
    whole, _ = baseline(u, "working")
    frame = whole.frame
    (taken,) = [
        r
        for r in read(ROOT / "g88/results/options.tsv.gz")
        if r["kind"] == "unit" and r["least"] == "1"
    ]
    stopped = set(taken["released"].split(","))
    terms = {
        tuple(r["term"].split("/"))
        for r in read(ROOT / "g88/results/sources.tsv.gz")
        if set(r["units"].split(",")) - stopped
    }
    state = frame.solve(terms)
    assert not state.conflicts
    changed = sorted(
        r["node"]
        for r in read(ROOT / "g88/results/changes.tsv.gz")
        if r["kind"] == "unit" and r["prior_sets"] == "1"
    )
    columns = sorted(state.upper[changed[0]] - state.lower[changed[0]])
    assert all(state.upper[n] - state.lower[n] == set(columns) for n in changed)
    possible = {None: set()}
    for n in changed:
        v = n
        path = set()
        while v:
            if v in changed:
                path.add(v)
            v = frame.parent[v]
        possible[n] = path
    codes = {
        n: "".join(str(int(q in path)) for q in changed) for n, path in possible.items()
    }
    witness = defaultdict(set)
    for j, n in enumerate(changed):
        if j % 10 == 0:
            print(j, flush=True)
        expanded = frame.solve(terms | {(n, b, "in") for b in columns})
        assert not expanded.conflicts
        assert all(
            expanded.lower[q] - state.lower[q]
            == (set(columns) if q in possible[n] else set())
            for q in changed
        )
        for v in frame.targets:
            extra = expanded.lower[v] - state.lower[v]
            assert extra <= set(columns)
            if extra:
                witness[v].update(extra)
    # Parent/child and sibling constraints are per block. Check that any subset
    # of additions at each node still obeys that node's ordered stages.
    for n, items in witness.items():
        for size in range(len(items) + 1):
            for add in combinations(items, size):
                assert admissible(frame.targets[n], state.lower[n] | set(add))
    stored = list(read(DIR / "patterns.tsv"))
    for bit, b in enumerate(columns):
        assert {
            r["bits"] for r in stored if r["block"] == b and int(r["bit"]) == bit
        } == set(codes.values())
    expected = prod([len(possible)] * len(columns))
    (summary,) = read(DIR / "summary.tsv")
    assert int(summary["joint"]) == expected
    nodefreq = Counter()
    for n, path in possible.items():
        nodefreq.update(path)
    for row in read(DIR / "nodes.tsv"):
        m = int(row["mask"])
        n = row["node"]
        k = nodefreq[n]
        assert int(row["count"]) == k ** m.bit_count() * (len(possible) - k) ** (
            len(columns) - m.bit_count()
        )
    pairfreq = Counter()
    for row in read(DIR / "pairs.tsv.gz"):
        a, b = row["node"], row["other"]
        h = sum(a in path and b in path for path in possible.values())
        one = nodefreq[a] - h
        two = nodefreq[b] - h
        neither = len(possible) - h - one - two
        entries = []
        for x, y in product(range(16), repeat=2):
            freq = (
                h ** (x & y).bit_count()
                * one ** (x & ~y).bit_count()
                * two ** (~x & y).bit_count()
                * neither ** (4 - (x | y).bit_count())
            )
            entries.append(freq)
        assert entries == list(map(int, row["counts"].split(",")))
        assert sum(bool(x) for x in entries) == int(row["possible"])
        for k in ("impossible", "example"):
            x, y = map(int, row[k].split(","))
            assert bool(entries[x * 16 + y]) == (k == "example")
        pairfreq["ancestor" if h else "exclusive"] += 1
    print(
        len(witness),
        "nodes with possible additions,",
        expected,
        "configurations,",
        pairfreq,
    )


if __name__ == "__main__":
    main()
