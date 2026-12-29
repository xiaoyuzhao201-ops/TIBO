"""G85. Native joint triples before any filtering by historical coverage."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g73.independent.trees import index

from .benchmark import deliver
from .boundary_input import Design
from .early_decisions import source
from .inner_counts import HOME as ORIGINAL
from .legacy_five_counts import PANELS, STUDY, possibilities, tally
from .published_panels import numerical
from .systematics import ensure, rows

HOME = STUDY / "g85"
VERSION = "g20261229.85"
KEY = ("panel", "node", "block", "record")


def key(r):
    return tuple(r[k] for k in KEY)


def previous():
    anchors = {
        r["unit"]: r["record"]
        for r in rows(source(STUDY / "g43/counts", "units.tsv.gz"))
    }
    for r in rows(source(STUDY / "g43/counts", "margins.tsv.gz")):
        values = tuple(int(r["OL_" + j]) + int(r["OR_" + j]) for j in "ABCU")
        if sum(values):
            yield (
                (r["panel"], r["node"], anchors[r["unit"]], int(r["position"])),
                values,
            )
    for r in rows(source(STUDY / "g64/counts", "cells.tsv.gz")):
        if r["question"] == "O" and r["node"] in ("i10-n08258", "i10-n02923"):
            values = tuple(int(r[c]) for c in ("xz", "xy", "yz", "u"))
            if sum(values):
                yield (r["panel"], r["node"], r["record"], int(r["position"])), values


def replay(trees):
    allowed = {r["triple"] for r in possibilities()}
    d = Design()
    refs = set(d.registered["nuclear"].values())
    groups = defaultdict(lambda: defaultdict(list))
    outs = {}
    old = dict(previous())
    for r in rows(source(ORIGINAL / "counts", "quartets.tsv.gz")):
        if not r["vote"]:
            continue
        n = r["node"]
        if n not in outs:
            a, b, c = d.arms(n, PANELS[0])
            outs[n] = sum(1 << i for i in refs - set(a + b + c))
        groups[r["panel"], int(r["position"])][key(r)].append(r)
    data = []
    for p in PANELS:
        for i, (locus, raw) in enumerate(numerical(trees, p)):
            if i % 100 == 0:
                print(p, i, flush=True)
            batch = groups.pop((p, i), {})
            if not batch:
                continue
            tree = index(raw, None)
            for k, entries in batch.items():
                panel, n, _, record = k
                mask = outs[n] & tree[0][0]
                ensure(mask, "missing exterior")
                check = Counter()
                for j, r in enumerate(entries):
                    ensure(r["locus"] == locus and panel == p, "G67 order")
                    bins = tally(tree, *(int(r[a]) for a in "eLRC"), mask, r["vote"])
                    ensure(bins.keys() <= allowed, "impossible joint")
                    vals = {x: y.bit_count() for x, y in bins.items()}
                    for triple, count in vals.items():
                        if j == 0:
                            check[triple[1]] += count
                        check[triple[2]] += count
                    data.append(
                        {c: v for c, v in r.items() if c != "missing"}
                        | {
                            "counts": ",".join(
                                f"{x}={y}" for x, y in sorted(vals.items())
                            )
                        }
                    )
                ensure(
                    tuple(check[x] for x in "ABCU") == old[p, n, record, i], "O replay"
                )
    ensure(not groups, "unvisited G67")
    return {"observed": data}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "counts", replay(a.trees), a.out is None))
