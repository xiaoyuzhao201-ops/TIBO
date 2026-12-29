"""G76. Disjoint exterior branches on the unchanged binary G10 scaffold."""

import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from study.g73.independent.trees import arms, classify, index

from .benchmark import deliver
from .early_decisions import source
from .early_kew import originals
from .legacy_outer_counts import CODES, PANELS, STUDY
from .legacy_outer_counts import HOME as BASE
from .published_panels import numerical
from .systematics import ensure, rows, tsv

HOME = STUDY / "g76"
VERSION = "g20261228.76"


def partition():
    parent = {}
    children = defaultdict(set)
    origins = {}
    for r in rows(source(STUDY / "g27/g23/inputs", "scaffold.tsv.gz")):
        n = r["node"]
        parent[n] = r["parent"]
        children[r["parent"]].add(n)
        if r["left"]:
            origins[r["left"]] = n
    maps = defaultdict(dict)
    for r in rows(source(BASE / "counts", "links.tsv.gz")):
        maps[r["version"]][origins[r["left"]]] = int(r["tip"])
    scope = {
        (r["version"], r["node"]): int(r["D"])
        for r in rows(source(BASE / "counts", "coverage.tsv"))
        if not r["missing"]
    }
    for (v, n), total in sorted(scope.items()):
        layers = []
        tip = parent[n]
        while parent[tip]:
            (sister,) = children[parent[tip]] - {tip}
            layers.append(sister)
            tip = parent[tip]
        members = defaultdict(list)
        order = set(layers)
        for leaf, t in maps[v].items():
            while leaf and leaf not in order:
                leaf = parent[leaf]
            if leaf:
                members[leaf].append(t)
        ensure(sum(map(len, members.values())) == total, "lost exterior leaves")
        for j, s in enumerate(layers, 1):
            values = members[s]
            yield {
                "version": v,
                "node": n,
                "step": j,
                "sister": s,
                "size": len(values),
                "tips": ",".join(map(str, sorted(values))),
            }


def replay(directory, trees):
    versions = {v: arms(v) for v in ("1.1", "2.1")}
    locations = list(partition())
    groups = defaultdict(list)
    for r in locations:
        groups[r["version"], r["node"]].append(
            sum(1 << int(x) for x in r["tips"].split(",") if x)
        )
    archived = defaultdict(list)
    for r in rows(source(BASE / "counts", "cells.tsv.gz")):
        if r["AA"]:
            archived[int(r["position"]), r["version"]].append(r)
    zs = {p: iter(numerical(trees, p)) for p in PANELS}
    files = originals()
    cells = []
    for i in range(353):
        if i % 50 == 0:
            print(i, flush=True)
        current = {}
        for p, it in zs.items():
            locus, raw = next(it)
            current[p] = index(raw, None)
        for v, (ids, active) in versions.items():
            if (i, v) not in archived:
                continue
            raw = (directory / f"{v}-{locus}.tree").read_bytes()
            ensure(
                sha256(raw).hexdigest() == files[v, locus]["sha256"],
                "legacy file mismatch",
            )
            old = index(raw, ids, True)
            for r in archived.pop((i, v)):
                ensure(locus == r["locus"], "original order changed")
                n, e = r["node"], int(r["e"])
                new = current[r["panel"]]
                common = old[0][0] & new[0][0]
                inside, sister, exterior = active[n, e]
                out = exterior & common
                bins = groups[v, n]
                ensure(
                    sum(bins) == exterior and out.bit_count() == int(r["D"]),
                    "exterior mismatch",
                )
                counts = [[0] * 16 for _ in bins]
                for x in inside:
                    if not ((common >> x) & 1):
                        continue
                    (c,) = sister
                    ensure((common >> e) & 1 and (common >> c) & 1, "lost focal pair")
                    a, b = (classify(tree, e, x, c, out) for tree in (old, new))
                    for u, one in enumerate(a):
                        for w, two in enumerate(b):
                            share = one & two
                            if share:
                                for mask, row in zip(bins, counts, strict=True):
                                    row[4 * u + w] += (share & mask).bit_count()
                ensure(
                    tuple(map(sum, zip(*counts))) == tuple(int(r[k]) for k in CODES),
                    "G73 mismatch",
                )
                encoded = ";".join(
                    ",".join(map(str, values)) if any(values) else "-"
                    for values in counts
                )
                cells.append(
                    {
                        k: r[k]
                        for k in (
                            "version",
                            "panel",
                            "node",
                            "block",
                            "record",
                            "position",
                            "locus",
                        )
                    }
                    | {"counts": encoded}
                )
    ensure(
        not archived and all(next(it, None) is None for it in zs.values()),
        "unvisited trees",
    )
    return {"layers.tsv": tsv(locations), "observed": cells}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", required=True, type=Path)
    p.add_argument("--trees", required=True, type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(
        deliver(a.out or HOME / "counts", replay(a.originals, a.trees), a.out is None)
    )
