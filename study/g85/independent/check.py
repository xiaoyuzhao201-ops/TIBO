"""Check G43 projections, G85 bounds, and endpoint deletions without project imports."""

import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

STUDY = Path(__file__).resolve().parents[2]


def read(path):
    with (gzip.open if path.endswith(".gz") else open)(STUDY / path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def key(r):
    return r["panel"], r["node"], r["block"], r["record"]


def lower(shares):
    values = []
    for h in [-1, 0, 1]:
        part = [x for i, x in shares.items() if h < 0 or i % 2 == h]
        den = lcm(*(x.denominator for x in part))
        points = [int(x * den) for x in part]
        total = sum(points)
        values.append(Fraction(min(total - x for x in points), den * (len(part) - 1)))
    return min(values)


def edge(r):
    return tuple(
        (r[p + "node"], r[p + "block"], r[p + "action"]) for p in ("", "other_")
    )


def main():
    assert __debug__
    cells = defaultdict(lambda: defaultdict(Counter))
    for r in read("g85/counts/observed.tsv.gz"):
        for t in r["counts"].split(","):
            cells[key(r)][int(r["position"])][t[:3]] += int(t[4:])
    units = {r["unit"]: r for r in read("g43/counts/units.tsv.gz")}
    comparisons = 0
    for r in read("g43/counts/joint.tsv.gz"):
        m = units[r["unit"]]
        c = cells[r["panel"], r["node"], m["block"], m["record"]].get(
            int(r["position"]), Counter()
        )
        assert c.total() == int(r["n"])
        assert all(
            c[x + y + z] == int(r[y + z + x])
            for x in "ABCU"
            for y in "ABCU"
            for z in "ABCU"
        )
        comparisons += 1
    common = defaultdict(lambda: defaultdict(Counter))
    for r in read("g82/counts/observed.tsv.gz"):
        for part in r["counts"].split(";"):
            if part == "-":
                continue
            for value in part.split(","):
                common[key(r)][int(r["position"])][value[3:6]] += int(value[7:])
    checks = 0
    calls = {}
    for r in read("g85/results/profiles.tsv"):
        k = key(r)
        sel = r["window"]
        data = (
            cells[k]
            if sel == "native"
            else common[k]
            if sel == "paired"
            else {j: cells[k][j] for j in common[k]}
        )
        assert len(data) == int(r["n"]) and sum(
            v.total() for v in data.values()
        ) == int(r["quintets"])
        if not data:
            assert r["available"] == "0" and not r["inner"] and not r["joined"]
            continue
        assert r["available"] == "1"
        for j, q in enumerate(("I", "left", "right", "joint")):
            called = ""
            for v in ("BCC", "CCC") if j == 3 else "ABC":
                minimum = lower(
                    {
                        i: Fraction(
                            sum(
                                count
                                for t, count in c.items()
                                if (t if j == 3 else t[j]) == v
                            ),
                            c.total(),
                        )
                        for i, c in data.items()
                    }
                )
                assert Fraction(r[q + "_" + v]) == minimum
                checks += 1
                if minimum > Fraction(1, 2):
                    assert not called
                    called = v
            assert called == r[q]
        calls[sel, k] = r
    supported = defaultdict(list)
    for r in read("g67/results/decisions.tsv"):
        if r["rule"] == "native":
            supported[r["panel"], r["node"], r["block"]] = r["records"].split(",")
    decisions = {}
    for r in read("g85/results/decisions.tsv"):
        p, n, b, w, t = (r[c] for c in ("panel", "node", "block", "window", "test"))
        k = p if p.startswith("z24-") else "z24-loci"
        records = supported[p, n, b]
        assert sorted(records) == sorted(r["original"].split(","))
        passed = []
        missing = False
        for record in records:
            a = calls.get((w, (k, n, b, record)))
            if not a:
                missing = True
                continue
            direction = calls["native", (k, n, b, record)]["I"]
            if a["I"] == direction and (
                t == "inner"
                or (t == "marginal" and a["left"] == a["right"] == "C")
                or (t == "joined" and a["joint"] == direction + "CC")
            ):
                passed.append(record)
        state = "retained" if passed else "unavailable" if missing else "not_retained"
        assert state == r["state"] and sorted(passed) == sorted(
            filter(None, r["confirmed"].split(","))
        )
        decisions[p, w, t, n, b] = state
    graphs = defaultdict(set)
    for r in read("g44/results/edges.tsv.gz"):
        if r["layer"] == "working" and r["scope"] == "split":
            graphs[r["panel"]].add(edge(r))
    actual = defaultdict(set)
    for r in read("g85/results/edges.tsv.gz"):
        actual[r["panel"], r["window"], r["test"], r["defer"]].add(edge(r))
    scenarios = 0
    for r in read("g85/results/summary.tsv"):
        p, w, t, d = (r[c] for c in ("panel", "window", "test", "defer"))
        left = set()
        for pair in graphs[p]:
            if any(
                (d == "both" or d == a)
                and decisions.get((p, w, t, n, b)) == "not_retained"
                for n, b, a in pair
            ):
                continue
            left.add(pair)
        assert left == actual.pop((p, w, t, d), set()) and len(left) == int(
            r["remaining"]
        )
        assert sum(x[:2] == y[:2] for x, y in left) == int(r["direct_left"])
        scenarios += 1
    assert not actual
    print(comparisons, "G43 cells,", checks, "bounds,", scenarios, "scenarios")


if __name__ == "__main__":
    main()
