"""G79. Equal weights across visible exterior branches, paired by original marker."""

import argparse
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_distance import HOME as BASE
from .legacy_distance import assess
from .legacy_outer import KEY
from .systematics import ensure, rows, tsv

HOME = BASE.parent / "g79"
VERSION = "g20261229.79"


def combine(seq):
    units = lcm(*(v[0] for v in seq))
    weights = [units // v[0] for v in seq]
    return (
        units * len(seq),
        *(
            sum(w * v[j] for v, w in zip(seq, weights, strict=True))
            for j in range(1, 7)
        ),
    )


def delta(x, y, j):
    values = {i: Fraction(x[i][j], x[i][0]) - Fraction(y[i][j], y[i][0]) for i in y}
    lows = []
    for h in (None, 0, 1):
        group = [v for i, v in values.items() if h is None or i % 2 == h]
        if len(group) >= 2:
            lows.append((sum(group) - max(group)) / (len(group) - 1))
    return {
        "n": len(values),
        "positive": sum(v > 0 for v in values.values()),
        "negative": sum(v < 0 for v in values.values()),
        "tied": sum(v == 0 for v in values.values()),
        "mean": str(sum(values.values()) / len(values)) if values else "",
        "minimum": str(min(lows)) if len(lows) == 3 else "",
    }


def both(r):
    return r["K"] == r["Z"] == "C"


def summarize(history):
    calls = [both(r) for r in history]
    first = calls.index(True) + 1 if any(calls) else ""
    stable = (
        len(calls) - calls[::-1].index(False) + 1
        if calls[-1] and not all(calls)
        else 1
        if all(calls)
        else ""
    )
    return {
        "first_C": first,
        "stable_C": stable,
        "lost_after_C": calls[first:].count(False) if first else "",
    }


def assemble():
    data = defaultdict(dict)
    for r in rows(source(BASE / "counts", "observed.tsv.gz")):
        k = tuple(r[c] for c in KEY)
        seq = {}
        for j, t in enumerate(r["counts"].split(";"), 1):
            if t == "-":
                continue
            q = list(map(int, t.split(",")))
            seq[j] = (
                sum(q),
                *(sum(q[x : x + 4]) for x in (0, 4, 8)),
                *(sum(q[x::4]) for x in range(3)),
            )
        data[k][int(r["position"])] = seq
    old = defaultdict(list)
    for r in rows(source(BASE / "results", "profiles.tsv.gz")):
        old[tuple(r[c] for c in KEY)].append(r)
    profiles, summary, positions, differences = [], [], [], []
    ensure(data.keys() == old.keys(), "G76 scope")
    for k, ordered in sorted(data.items()):
        key = dict(zip(KEY, k, strict=True))
        history = []
        active = defaultdict(list)
        equal = {}
        for j, r in enumerate(old[k], 1):
            for i, seq in ordered.items():
                if j in seq:
                    active[i].append(seq[j])
                    equal[i] = combine(active[i])
            n = int(r["cumulative"])
            grade = assess(equal, n)
            ensure(
                len(equal) == int(r["near_n"]) and j == int(r["step"]),
                "coverage mismatch",
            )
            row = (
                key
                | {
                    "step": j,
                    "cumulative": n,
                    "leaf_K": r["near_K"],
                    "leaf_Z": r["near_Z"],
                }
                | grade
            )
            history.append(row)
        ensure(active.keys() == ordered.keys(), "missing G76 contribution")
        profiles.extend(history)
        eligible = {i: s for i, s in active.items() if len(s) >= 3}
        summary.append(
            key
            | {
                "steps": len(history),
                "all_n": len(active),
                "eligible": len(eligible),
                "full_K": row["K"],
                "full_Z": row["Z"],
            }
            | summarize(history)
        )
        arms = {
            name: {i: s[pos] for i, s in eligible.items()}
            for name, pos in (("closest", 0), ("second", 1), ("farthest", -1))
        }
        arms["leaf"] = {
            i: tuple(map(sum, zip(*s, strict=True))) for i, s in eligible.items()
        }
        arms["equal"] = {i: equal[i] for i in eligible}
        for name, entries in arms.items():
            positions.append(key | {"window": name} | assess(entries, n))
        for name in ("second", "farthest"):
            for side, j in (("K", 3), ("Z", 6)):
                differences.append(
                    key
                    | {"window": name, "source": side}
                    | delta(arms[name], arms["closest"], j)
                )
    return {
        "profiles": profiles,
        "summary.tsv": tsv(summary),
        "positions.tsv": tsv(positions),
        "differences.tsv": tsv(differences),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
