"""G73. Compare outer exclusions and inner admissions on the same observed runs."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_outer_counts import CODES, HOME, STUDY
from .residual import grade
from .systematics import ensure, rows, tsv

KEY = ("version", "panel", "node", "block", "record")


def paired():
    outside = defaultdict(dict)
    inside = defaultdict(lambda: defaultdict(Counter))
    for r in rows(source(HOME / "counts", "cells.tsv.gz")):
        k = tuple(r[f] for f in KEY)
        i = int(r["position"])
        if r["AA"] != "":
            vals = Counter({c: int(r[c]) for c in CODES})
            ensure(
                i not in outside[k]
                and sum(vals.values()) == int(r["A"]) * int(r["C"]) * int(r["D"]) > 0,
                "O volume",
            )
            outside[k][i] = vals
    for r in rows(source(STUDY / "g70/results", "pairs.tsv.gz")):
        k = tuple(r[f] for f in KEY)
        inside[k][int(r["position"])][r["Kew"] + r["Z24"]] += 1
    ensure(
        inside.keys() == {k for k in outside if k[0] == "2.1"}, "missing I counterpart"
    )
    return outside, inside


def decision(seq, side):
    entries = {}
    for i, counts in seq.items():
        total = sum(counts.values())
        entries[i] = (
            total,
            *(sum(n for pair, n in counts.items() if pair[side] == x) for x in "ABC"),
        )
    g = grade(entries)
    v = (
        g["vote"]
        if g["vote"] in ("A", "B", "C") and g["vote"] == g["half0"] == g["half1"]
        else ""
    )
    return g, v


def assemble():
    outside, inside = paired()
    profiles, summary, joints, limits = [], [], [], []
    for k, outer in sorted(outside.items()):
        inner = inside.get(k)
        for window in ("own", "both") if inner else ("own",):
            key = dict(zip(KEY, k, strict=True), window=window)
            calls = {}
            for q, data in (("O", outer), ("I", inner)):
                if data is None:
                    continue
                seq = (
                    data
                    if window == "own"
                    else {i: data[i] for i in outer.keys() & inner.keys()}
                )
                totals = sum(seq.values(), Counter())
                calls[q + "_n"] = len(seq)
                calls[q + "_quartets"] = sum(totals.values())
                joints.append(
                    dict(**key, question=q, **{code: totals[code] for code in CODES})
                )
                for side, name in enumerate(("K", "Z")):
                    g, v = decision(seq, side)
                    calls[name + "_" + q] = v
                    profile = dict(**key, question=q, source=name)
                    profiles.append(dict(**profile, **g, direction=v))
                    for h in ("all", "0", "1"):
                        entries = [
                            a for i, a in seq.items() if h == "all" or i % 2 == int(h)
                        ]
                        result = dict(**profile, half=h, n=len(entries))
                        for x in "ABC":
                            fs = [
                                Fraction(
                                    sum(n for c, n in a.items() if c[side] == x),
                                    sum(a.values()),
                                )
                                for a in entries
                            ]
                            result[x] = (
                                str((sum(fs) - max(fs)) / (len(fs) - 1))
                                if len(fs) > 1
                                else ""
                            )
                        limits.append(result)
            a, b = calls["K_O"], calls["Z_O"]
            reject = lambda x: x in ("B", "C")
            summary.append(
                dict(
                    **key,
                    O_n=calls["O_n"],
                    O_quartets=calls["O_quartets"],
                    K_O=a,
                    Z_O=b,
                    I_n=calls.get("I_n", ""),
                    I_quartets=calls.get("I_quartets", ""),
                    K_I=calls.get("K_I", ""),
                    Z_I=calls.get("Z_I", ""),
                    I_available=int(bool(inner)),
                    both_exclude=int(reject(a) and reject(b)),
                    same_exclusion=int(reject(a) and a == b),
                    K_dual=int(reject(a) and reject(calls["K_I"])) if inner else "",
                    Z_dual=int(reject(b) and reject(calls["Z_I"])) if inner else "",
                )
            )
    return {
        k + ".tsv": tsv(v)
        for k, v in (
            ("summary", summary),
            ("profiles", profiles),
            ("joint", joints),
            ("limits", limits),
        )
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
