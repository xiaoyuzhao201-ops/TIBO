"""Independent G76 replay via G73's e-rooted sectors and G10 descendant projection."""

import argparse
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

from tibo.boundary_input import STUDY, Design
from tibo.early_decisions import source
from tibo.early_kew import map_old, originals
from tibo.eminium_old import masks
from tibo.legacy_outer_counts import PANELS, plan
from tibo.published_panels import numerical
from tibo.quartet_rows import integers, leaves
from tibo.systematics import ensure, rows

HERE = STUDY / "g76/counts"


def replay(directory, trees):
    plans, _, _ = plan()
    d = Design()
    tree = d.tree
    refs = d.registered["nuclear"]
    sets = defaultdict(list)
    for row in rows(source(HERE, "layers.tsv")):
        v, n = row["version"], row["node"]
        active = plans[v][1]
        exterior = next(e for key, a, c, e in active if key["node"] == n)
        sisters = sets[v, n]
        t = tree.parent[n]
        for _ in sisters:
            t = tree.parent[t]
        (s,) = (m for m in tree.children[tree.parent[t]] if m != t)
        check = {refs[m] for m in tree.descendants(s) if m in refs} & exterior
        ensure(
            s == row["sister"] and ",".join(map(str, sorted(check))) == row["tips"],
            "bad distance class",
        )
        sisters.append(sum(1 << i for i in check))
    actual = {}
    for r in rows(source(HERE, "observed.tsv.gz")):
        actual[r["version"], r["panel"], r["node"], r["record"], r["locus"]] = r[
            "counts"
        ]
    files = originals()
    panels = {p: iter(numerical(trees, p)) for p in PANELS}
    total = 0
    for i in range(353):
        current = {}
        if i % 50 == 0:
            print(i, flush=True)
        for p, it in panels.items():
            gene, raw = next(it)
            tree = integers(raw)
            current[p] = tree, leaves(tree)
        for v, (ids, active) in plans.items():
            if (v, gene) not in files:
                continue
            raw = (directory / f"{v}-{gene}.tree").read_bytes()
            ensure(sha256(raw).hexdigest() == files[v, gene]["sha256"], "tree mismatch")
            old, _, changed = map_old(raw, ids)
            ensure(not changed, "changed Kew tag")
            seen = leaves(old)
            for key, a, c, d in active:
                e = key["e"]
                if e not in seen or not a & seen or not c & seen:
                    continue
                aa, cc, dd = a & seen, c & seen, d & seen
                first = None
                for panel, (z, tips) in current.items():
                    if e not in tips or not aa & tips or not cc & tips or not dd & tips:
                        continue
                    if first is None:
                        first = masks(old, aa, cc, dd, e)
                    second = masks(z, aa & tips, cc & tips, dd & tips, e)
                    values = actual.pop(
                        (v, panel, key["node"], key["record"], gene)
                    ).split(";")
                    for group, entry in zip(sets[v, key["node"]], values, strict=True):
                        want = (
                            [0] * 16
                            if entry == "-"
                            else list(map(int, entry.split(",")))
                        )
                        for pair, bins in second.items():
                            for j, mask in enumerate(first[pair]):
                                m = mask & group
                                if m:
                                    for k, n in enumerate(bins):
                                        want[j * 4 + k] -= (m & n).bit_count()
                        ensure(not any(want), "different G76 quartet count")
                        total += 1
    ensure(
        not actual and all(next(it, None) is None for it in panels.values()),
        "unmatched cells",
    )
    print(total, "distance bins verified")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--originals", type=Path, required=True)
    p.add_argument("--trees", type=Path, required=True)
    a = p.parse_args()
    replay(a.originals, a.trees)
