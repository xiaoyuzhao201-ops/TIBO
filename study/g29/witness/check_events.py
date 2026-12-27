"""Brute-force tests for assignments and edge counts on small binary trees."""

import argparse
import sys
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import events
import witness as w


def shapes(n, lo=0):
    if n == 1:
        yield str(lo)
    for split in range(1, n):
        for a in shapes(split, lo):
            for b in shapes(n - split, lo + split):
                yield a, b


def brute(nodes, states):
    edges = [
        (i, j)
        for i, branch in enumerate(nodes)
        if not isinstance(branch, str)
        for j in branch
    ]
    choices = [
        (states[node],) if isinstance(node, str) and states[node] != "?" else (0, 1)
        for node in nodes
    ]
    choices[-1] = (0,)
    best = len(nodes) + 1
    counts, changes = Counter(), Counter()
    for assignment in product(*choices):
        diff = [(i, j) for i, j in edges if assignment[i] != assignment[j]]
        if len(diff) > best:
            continue
        if len(diff) < best:
            best = len(diff)
            counts.clear()
            changes.clear()
        g = sum(assignment[j] for i, j in diff)
        counts[g] += 1
        for edge in diff:
            changes[g, edge, assignment[edge[0]]] += 1
    return best, counts, changes


def tiny():
    cases = vectors = 0
    for n in range(2, 6):
        for tree in shapes(n):
            nodes = events.postorder(tree)
            for colors in product((0, 1, "?"), repeat=n):
                states = {str(i): x for i, x in enumerate(colors)}
                k, counts, changes = brute(nodes, states)
                cells = events.inside(nodes, states)
                w.check(cells[len(nodes) - 1, 0][:2] == (k, counts), "inside")
                cases += 1
                for g in counts:
                    total, edges = events.outside(nodes, cells, g)
                    w.check(
                        total == counts[g] and len(edges) == len(nodes) - 1, "histories"
                    )
                    for edge, result in edges.items():
                        w.check(
                            result == (changes[g, edge, 0], changes[g, edge, 1]),
                            "outside",
                        )
                    vectors += 1
    print("tiny cases", cases, "vectors", vectors)


def full(archive, folder):
    trees, target = w.inputs(
        w.G29 / "trees/nodes.tsv.gz", w.G29 / "refinements/spectra.tsv.gz"
    )
    coding = w.labels(trees, archive)
    w.audit(folder, trees, target, coding)
    ntrees = vectors = 0
    for row in w.table(folder / "trees.tsv.gz"):
        tree = w.decode(row["newick"])
        nodes = events.postorder(tree)
        labels, _ = events.identities(nodes, trees[row["group"] + "_working"])
        w.check(len(set(labels)) == len(nodes), "node labels")
        for t in w.TREATMENTS:
            states = coding[row["group"], t]
            cells = events.inside(nodes, states)
            k, counts, _ = cells[len(nodes) - 1, 0]
            w.check((k, set(counts)) == w.history(tree, states)[0], "inside")
            ntrees += 1
            for g in counts:
                events.outside(nodes, cells, g)
                vectors += 1
    print("tree-treatment pairs", ntrees, "vectors", vectors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--folder", type=Path, default=w.BASE)
    args = parser.parse_args()
    tiny()
    if args.chen:
        full(args.chen, args.folder)
