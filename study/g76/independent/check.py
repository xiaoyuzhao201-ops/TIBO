"""Standalone verification of G76 counts, all withdrawals and decision summaries."""

import csv
import gzip
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
KEY = ["version", "panel", "node", "block", "record"]


def read(name):
    op = gzip.open if name.endswith(".gz") else open
    with op(BASE / name, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def key(r):
    return tuple(r[c] for c in KEY)


def check(data, r, prefix, d):
    n = len(data)
    n1 = sum(i % 2 for i in data)
    assert tuple(int(r[prefix + "_" + j]) for j in ("n", "n0", "n1")) == (n, n - n1, n1)
    for j, s in enumerate("KZ"):
        called = (
            "no_registration"
            if not d
            else "unobserved"
            if not n
            else "insufficient"
            if min(n1, n - n1) < 2
            else "unresolved"
        )
        for letter in "ABC":
            want = r[prefix + "_" + s + "_" + letter]
            if min(n1, n - n1) < 2:
                assert not want
                continue
            idx = [i for i in range(16) if "ABCU"[(i % 4 if j else i // 4)] == letter]
            shares = [
                (i, Fraction(sum(vals[k] for k in idx), sum(vals)))
                for i, vals in data.items()
            ]
            lowest = []
            for h in [-1, 0, 1]:
                group = [x for i, x in shares if h < 0 or i % 2 == h]
                den = lcm(*(x.denominator for x in group))
                points = [x.numerator * (den // x.denominator) for x in group]
                total = sum(points)
                minimum = min(total - v for v in points)
                lowest.append(Fraction(minimum, (len(points) - 1) * den))
            assert Fraction(want) == min(lowest)
            if min(lowest) > Fraction(1, 2):
                assert called == "unresolved"
                called = letter
        assert called == r[prefix + "_" + s]
    return 6 if min(n1, n - n1) >= 2 else 0


def main():
    assert __debug__, "run without -O"
    globaldata = defaultdict(dict)
    for r in read("../g73/counts/cells.tsv.gz"):
        if r["AA"]:
            globaldata[key(r)][int(r["position"])] = [
                int(r[x + y]) for x in "ABCU" for y in "ABCU"
            ]
    local = defaultdict(dict)
    for r in read("counts/observed.tsv.gz"):
        local[key(r)][int(r["position"])] = [
            [0] * 16 if t == "-" else list(map(int, t.split(",")))
            for t in r["counts"].split(";")
        ]
    assert globaldata.keys() == local.keys()
    layers = {
        (r["version"], r["node"], r["step"]): r for r in read("counts/layers.tsv")
    }
    profiles = defaultdict(list)
    count = 0
    extent = defaultdict(int)
    for r in read("results/profiles.tsv.gz"):
        k = key(r)
        j = int(r["step"])
        assert j == len(profiles[k]) + 1
        layer = layers[r["version"], r["node"], r["step"]]
        assert r["sister"] == layer["sister"] and r["size"] == layer["size"]
        extent[k] += int(layer["size"])
        assert extent[k] == int(r["cumulative"])
        shell = {i: x[j - 1] for i, x in local[k].items() if any(x[j - 1])}
        near = {
            i: list(map(sum, zip(*x[:j], strict=True)))
            for i, x in local[k].items()
            if any(map(any, x[:j]))
        }
        if j == len(next(iter(local[k].values()))):
            assert near == globaldata[k]
        scope = {i: globaldata[k][i] for i in near}
        for name, data in (("near", near), ("scope", scope), ("shell", shell)):
            count += check(
                data, r, name, extent[k] if name != "shell" else int(layer["size"])
            )
        profiles[k].append(r)
    for r in read("results/summary.tsv"):
        k = key(r)
        history = profiles.pop(k)
        assert len(history) == int(r["steps"]) == len(next(iter(local[k].values())))
        assert extent[k] == int(r["D"])
        for item in (
            "first_registered",
            "first_measured",
            "first_adequate",
            "first_C",
            "first_scope_C",
            "stable_C",
            "lost_after_C",
        ):
            flags = [
                {
                    "first_registered": int(a["size"]) > 0,
                    "first_measured": int(a["near_n"]) > 0,
                    "first_adequate": min(int(a["near_n0"]), int(a["near_n1"])) >= 2,
                    "first_scope_C": a["scope_K"] == a["scope_Z"] == "C",
                }.get(item, a["near_K"] == a["near_Z"] == "C")
                for a in history
            ]
            pos = flags.index(True)
            value = (
                flags[pos:].count(False)
                if item == "lost_after_C"
                else next(i + 1 for i in range(len(flags)) if all(flags[i:]))
                if item == "stable_C"
                else pos + 1
            )
            assert value == int(r[item])
    assert not profiles
    print(count, "lower bounds verified")


if __name__ == "__main__":
    main()
