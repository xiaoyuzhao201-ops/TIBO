"""Localise changes over tied assignments on one G29 witness, root fixed at 0."""

import argparse
import sys
from collections import Counter
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import witness as w


def postorder(tree):
    nodes = []

    def visit(x):
        rec = x if isinstance(x, str) else tuple(visit(c) for c in x)
        nodes.append(rec)
        return len(nodes) - 1

    visit(tree)
    return nodes


def identities(nodes, source):
    names, masks, trees = [], [], []
    for i, node in enumerate(nodes):
        if isinstance(node, str):
            mask, name, text = source.bits[node], node, node
        else:
            left, right = node
            mask = masks[left] | masks[right]
            name = source.labels.get(mask, f"f29-{i + 1}")
            text = f"({trees[left]},{trees[right]}){name}"
        names.append(name)
        masks.append(mask)
        trees.append(text)
    return names, trees[-1] + ";"


def inside(nodes, labels):
    # Each cell stores the optimum, counts by gain number and all tied forks.
    cells = {}
    for i, node in enumerate(nodes):
        for p in (0, 1):
            if isinstance(node, str):
                allowed = labels[node] in (p, "?")
                cells[i, p] = (0, {0: 1}, []) if allowed else (float("inf"), {}, [])
                continue
            left, right = node
            best = float("inf")
            tally = Counter()
            tied = []
            for a, b in product((0, 1), repeat=2):
                u, ca, _ = cells[left, a]
                v, cb, _ = cells[right, b]
                total = u + v + (a != p) + (b != p)
                if not ca or not cb or total > best:
                    continue
                if total < best:
                    best, tally, tied = total, Counter(), []
                tied.append((a, b))
                for g, wa in ca.items():
                    for h, wb in cb.items():
                        tally[g + h + (a > p) + (b > p)] += wa * wb
            cells[i, p] = best, tally, tied
    return cells


def outside(nodes, cells, gains):
    cost, counts, _ = cells[len(nodes) - 1, 0]
    w.check(gains in counts, ("allowed gains", sorted(counts)))
    total = counts[gains]
    contexts = [Counter() for _ in nodes]
    contexts[-1][0, gains] = 1
    events = {}
    for i in reversed(range(len(nodes))):
        if isinstance(nodes[i], str):
            continue
        left, right = nodes[i]
        changes = {left: [0, 0], right: [0, 0]}
        for (p, g), n in contexts[i].items():
            for a, b in cells[i, p][2]:
                rem = g - (a > p) - (b > p)
                right_counts = cells[right, b][1]
                for h, x in cells[left, a][1].items():
                    j = rem - h
                    y = right_counts.get(j, 0)
                    if not y:
                        continue
                    contexts[left][a, h] += n * y
                    contexts[right][b, j] += n * x
                    if a != p:
                        changes[left][p] += n * x * y
                    if b != p:
                        changes[right][p] += n * x * y
        for child in (left, right):
            w.check(
                sum(n * cells[child, q][1][h] for (q, h), n in contexts[child].items())
                == total,
                "edge partition",
            )
            w.check(sum(changes[child]) <= total, "edge multiplicity")
            events[i, child] = tuple(changes[child])
    for d, changes in enumerate((gains, cost - gains)):
        w.check(sum(r[d] for r in events.values()) == changes * total, "event sum")
    return total, events


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness")
    parser.add_argument("--folder", type=Path, default=w.BASE)
    parser.add_argument("--nodes", type=Path, default=w.G29 / "trees/nodes.tsv.gz")
    parser.add_argument(
        "--spectra", type=Path, default=w.G29 / "refinements/spectra.tsv.gz"
    )
    parser.add_argument("--chen", type=Path)
    parser.add_argument("--treatment", choices=w.TREATMENTS, default="native")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--gains", type=int)
    mode.add_argument(
        "--annotated", action="store_true", help="number inserted nodes in Newick"
    )
    args = parser.parse_args()
    trees, target = w.inputs(args.nodes, args.spectra)
    matches = [
        r for r in w.table(args.folder / "trees.tsv.gz") if r["witness"] == args.witness
    ]
    w.check(
        len(matches) == 1 and w.key(matches[0]["newick"]) == args.witness, "identifier"
    )
    row = matches[0]
    group = row["group"]
    src = trees[group + "_working"]
    tree = w.decode(row["newick"])
    newick, masks = w.encode(tree, src)
    w.check(
        newick == row["newick"] and trees[group + "_strict"].labels.keys() <= masks,
        "topology",
    )
    nodes = postorder(tree)
    names, annotated = identities(nodes, src)
    if args.annotated:
        print(annotated)
        return
    w.check(args.chen is not None, "event counts need --chen")
    tags = w.labels(trees, args.chen)[group, args.treatment]
    cells = inside(nodes, tags)
    cost, counts, _ = cells[len(nodes) - 1, 0]
    w.check((cost, set(counts)) == w.history(tree, tags)[0], "fixed optimum")
    for view in row["views"].split(","):
        w.check(
            all((cost, g) in target[view, args.treatment] for g in counts), "spectrum"
        )
    total, events = outside(nodes, cells, args.gains)
    rows = [
        (
            args.witness,
            args.treatment,
            args.gains,
            cost - args.gains,
            names[i],
            names[j],
            x,
            y,
            total,
            int(x + y == total),
        )
        for (i, j), (x, y) in sorted(events.items())
        if x or y
    ]
    sys.stdout.buffer.write(
        w.tab(
            "witness treatment gains losses parent child gain_assignments loss_assignments total required",
            rows,
        )
    )


if __name__ == "__main__":
    main()
