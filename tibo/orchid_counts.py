"""G106. Paired raw topology observations for four distinct members of one block."""

import argparse
import functools
import operator
from collections import defaultdict
from pathlib import Path

from study.g73.independent.trees import index

from .benchmark import deliver
from .boundary_input import Design
from .early_decisions import source
from .legacy_five_counts import PANELS, STUDY, tally
from .published_panels import numerical
from .systematics import ensure, rows, tsv

HOME = STUDY / "g106"
VERSION = "g20261229.106"
BLOCK = "bec33aea327491eb49449"
FOCAL = "tbm008561"
OTHERS = ("tbm006320", "tbm006383", "tbm006456")
ORDER = (FOCAL, *OTHERS)


def replay(trees):
    d = Design()
    pool = set(d.registered["nuclear"].values())
    targets = defaultdict(dict)
    masks = {}
    refs = []
    for r in rows(source(STUDY / "g85/counts", "observed.tsv.gz")):
        if r["block"] != BLOCK:
            continue
        n = r["node"]
        if n not in masks:
            arms = d.arms(n, PANELS[0])
            masks[n] = sum(
                1 << i
                for i in pool
                - set(functools.reduce(operator.iadd, (list(x) for x in arms), []))
            )
            for name, tips in zip("LRC", arms, strict=True):
                refs.append(
                    {
                        "node": n,
                        "arm": name,
                        "tips": ",".join(map(str, sorted(tips))),
                        "n": len(tips),
                    }
                )
        k = (r["panel"], int(r["position"]))
        targets[k].setdefault((n, r["L"], r["R"], r["C"]), {})[r["record"]] = r
    entries = []
    for p in PANELS:
        for i, (locus, raw) in enumerate(numerical(trees, p)):
            if i % 100 == 0:
                print(p, i, flush=True)
            batch = targets.pop((p, i), {})
            if not batch:
                continue
            tree = index(raw, None)
            for (n, l, r, c), available in sorted(batch.items()):
                mask = masks[n] & tree[0][0]
                cells = {"": mask}
                for a in ORDER:
                    if a not in available:
                        cells = {k + "---": v for k, v in cells.items()}
                        continue
                    y = available[a]
                    ensure(y["locus"] == locus, "locus")
                    bins = tally(
                        tree, int(y["e"]), int(l), int(r), int(c), mask, y["vote"]
                    )
                    ensure(
                        {v: b.bit_count() for v, b in bins.items()}
                        == {s[:3]: int(s[4:]) for s in y["counts"].split(",")},
                        "changed margin",
                    )
                    cells = {
                        k + vote: x & b
                        for k, x in cells.items()
                        for vote, b in bins.items()
                        if x & b
                    }
                ensure(
                    sum(v.bit_count() for v in cells.values()) == mask.bit_count(),
                    "unmatched exterior",
                )
                entries.append(
                    {
                        "panel": p,
                        "node": n,
                        "position": i,
                        "locus": locus,
                        "L": l,
                        "R": r,
                        "C": c,
                        "counts": ",".join(
                            f"{k}={v.bit_count()}" for k, v in sorted(cells.items())
                        ),
                    }
                )
    ensure(not targets, "missing")
    return {
        "observed": entries,
        "arms.tsv": tsv(sorted(refs, key=lambda r: (r["node"], r["arm"]))),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "counts", replay(a.trees), a.out is None))
