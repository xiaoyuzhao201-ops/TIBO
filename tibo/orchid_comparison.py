"""G106. Evaluate swaps within the same registered orchid block."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .joint_membership import BASE, problem
from .legacy_five import evaluate
from .orchid_counts import BLOCK, FOCAL, HOME, ORDER, OTHERS, STUDY
from .systematics import ensure, rows, tsv


def profiles():
    records = defaultdict(lambda: defaultdict(Counter))
    pairs = defaultdict(Counter)
    old = {
        (r["panel"], r["node"], r["record"]): r
        for r in rows(source(STUDY / "g85/results", "profiles.tsv"))
        if r["window"] == "native" and r["block"] == BLOCK
    }
    for r in rows(source(HOME / "counts", "observed.tsv.gz")):
        p, n, i = r["panel"], r["node"], int(r["position"])
        for cell in r["counts"].split(","):
            bits, w = cell.split("=")
            w = int(w)
            data = {
                a: bits[3 * j : 3 * j + 3]
                for j, a in enumerate(ORDER)
                if bits[3 * j : 3 * j + 3] != "---"
            }
            for a, v in data.items():
                records[p, n, "native", "", a][i][v] += w
                if len(data) == 4:
                    records[p, n, "four", "", a][i][v] += w
            if FOCAL not in data:
                continue
            for a in OTHERS:
                if a not in data:
                    continue
                for b in (FOCAL, a):
                    records[p, n, "pair", a, b][i][data[b]] += w
                pairs[p, n, "pair", a][data[FOCAL] + data[a]] += w
                if len(data) == 4:
                    pairs[p, n, "four", a][data[FOCAL] + data[a]] += w
    out = []
    for (p, n, window, peer, a), x in sorted(records.items()):
        r = old[p, n, a]
        ans = evaluate(x)
        count = sum(c.total() for c in x.values())
        if window == "native":
            ensure(
                all(r[k] == str(v) for k, v in ans.items())
                and int(r["quintets"]) == count,
                "G85 mismatch",
            )
        out.append(
            dict(
                panel=p,
                node=n,
                window=window,
                peer=peer,
                record=a,
                original_I=r["original_I"],
                original_O=r["original_O"],
                observations=count,
                **ans,
            )
        )
    summary = []
    for (p, n, window, a), bins in sorted(pairs.items()):
        prefix = {"panel": p, "node": n, "window": window, "peer": a}
        same = sum(w for k, w in bins.items() if k[:3] == k[3:])
        diff = [sum(w for k, w in bins.items() if k[j] != k[j + 3]) for j in range(3)]
        summary.append(
            prefix
            | {
                "total": bins.total(),
                "same": same,
                "changed": bins.total() - same,
                "diff_I": diff[0],
                "diff_left": diff[1],
                "diff_right": diff[2],
                "cells": ",".join(f"{k}={v}" for k, v in sorted(bins.items())),
            }
        )
    ensure(len(out) == 112 and len(summary) == 48, "missing comparisons")
    return out, summary


def conditions():
    f, *_ = problem()
    shared = set()
    choices = {}
    for r in rows(source(BASE, "sources.tsv.gz")):
        if r["conflict"] == "0":
            shared.add(r["term"])
        elif r["term"].split("/")[1] == BLOCK:
            choices[r["term"]] = set(r["records"].split(","))
    options = {
        r["choice"]: set(r["retained"].split(","))
        for r in rows(source(STUDY / "g103/results", "factors.tsv"))
        if r["block"] == BLOCK
    }

    def solve(active):
        return f.closure.solve(
            {(f.id[n, b], a) for n, b, a in (t.split("/") for t in shared | active)}
        )

    out = []
    for group in (ORDER, OTHERS, (FOCAL,), *((a,) for a in OTHERS)):
        active = {k for k, s in choices.items() if s.intersection(group)}
        solution = solve(active)
        compatible = sorted(k for k, s in options.items() if solve(active | s).feasible)
        flags = []
        for n in ("i10-n08258", "i10-n08415"):
            flags.append(
                "".join(
                    a[0].upper() for a in ("in", "out") if f"{n}/{BLOCK}/{a}" in active
                )
            )
        out.append(
            {
                "kept": ",".join(group),
                "at_08258": flags[0],
                "at_08415": flags[1],
                "terms": len(active),
                "feasible": int(solution.feasible),
                "compatible": ",".join(compatible),
                "active": ",".join(sorted(active)),
            }
        )
    return out


def assemble():
    data, bins = profiles()
    return {
        "profiles": data,
        "changes.tsv": tsv(bins),
        "conditions.tsv": tsv(conditions()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
