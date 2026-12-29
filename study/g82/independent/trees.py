"""Replay each five-leaf observation by graph distances, without tree-split masks."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from tibo.early_decisions import source
from tibo.early_kew import map_old, originals
from tibo.legacy_outer_counts import PANELS, STUDY, plan
from tibo.published_panels import numerical
from tibo.quartet_rows import integers
from tibo.systematics import ensure, rows


def matrix(root):
    neighbors = defaultdict(list)

    def visit(node):
        if isinstance(node, int):
            return node
        v = -1 - len(neighbors)
        neighbors[v] = []
        for item in node:
            u = visit(item)
            neighbors[v].append(u)
            neighbors[u].append(v)
        return v

    visit(root)
    dist = {}

    def at(v):
        if v not in dist:
            found = {v: 0}
            queue = [v]
            for cur in queue:
                for u in neighbors[cur]:
                    if u not in found:
                        found[u] = found[cur] + 1
                        queue.append(u)
            dist[v] = found
        return dist[v]

    return at


def vote(a, b, c):
    if a == b == c:
        return "U"
    if a < b == c:
        return "A"
    if b < a == c:
        return "B"
    if c < a == b:
        return "C"
    raise ValueError("not a tree")


def triple(m, l, r, e, c):
    L, R, E, C = map(m, (l, r, e, c))
    fixed = vote(E[c] + L[r], E[l] + R[c], E[r] + L[c])

    def read(d):
        return (
            fixed
            + vote(E[l] + C[d], E[c] + L[d], E[d] + L[c])
            + vote(E[r] + C[d], E[c] + R[d], E[d] + R[c])
        )

    return read, E


def replay(directory, trees):
    ids, _ = plan()[0]["2.1"]
    groups = defaultdict(list)
    for r in rows(source(STUDY / "g76/counts", "layers.tsv")):
        if r["version"] == "2.1":
            groups[r["node"]].append([int(t) for t in r["tips"].split(",") if t])
    targets = defaultdict(list)
    for r in rows(source(STUDY / "g82/counts", "observed.tsv.gz")):
        targets[int(r["position"])].append(r)
    files = originals()
    panels = {p: iter(numerical(trees, p)) for p in PANELS}
    total = 0
    for i in range(353):
        if i % 50 == 0:
            print(i, flush=True)
        batch = targets.pop(i, [])
        current = {}
        for p, it in panels.items():
            locus, raw = next(it)
            if batch:
                current[p] = matrix(integers(raw))
        if not batch:
            continue
        raw = (directory / f"2.1-{locus}.tree").read_bytes()
        ensure(sha256(raw).hexdigest() == files["2.1", locus]["sha256"], "Kew digest")
        tree, _, renamed = map_old(raw, ids)
        ensure(not renamed, "changed identifier")
        old = matrix(tree)
        for r in batch:
            z = current[r["panel"]]
            query = [int(r[c]) for c in "LReC"]
            left, x = triple(old, *query)
            right, y = triple(z, *query)
            for arm, data in zip(
                groups[r["node"]], r["counts"].split(";"), strict=True
            ):
                expected = {
                    k: int(v)
                    for k, v in (s.split("=") for s in data.split(",") if s != "-")
                }
                observed = Counter(left(d) + right(d) for d in arm if d in x and d in y)
                ensure(observed == expected, "joint votes mismatch")
                total += observed.total()
    ensure(not targets, "incomplete replay")
    print(total, "matched five-leaf observations")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--originals", type=Path, required=True)
    a = p.parse_args()
    replay(a.originals, a.trees)
