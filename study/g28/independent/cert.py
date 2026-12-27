"""Recover a shortest implication certificate for every all18 failure."""

import argparse
import csv
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LEVELS, VIEWS, Input, Targets, name, rows


def mask(record_ids):
    data = bytearray(5000)
    for i in record_ids:
        data[i // 8] |= 1 << (i % 8)
    return int.from_bytes(data, "little")


def conflicts(inp, tree, level, condition, folder):
    full = mask(inp.all)
    focal = mask(inp.focal)
    anchors = [int(k[3:]) for k in sorted(tree.leaves, key=tree.order.get)]
    adjacency = defaultdict(list)

    def together(group, source, ref, role):
        if len(group) > 1:
            for x in group:
                adjacency[x].append((group, source, ref, role))

    for policy, units in inp.reg.items():
        for key, group in sorted(units.items()):
            together(group, policy, key, "unit")
    active = []
    retained = set(tree.base)
    for keys in tree.eq.values():
        retained.update(keys)
    if condition == 1:
        for pairs in tree.bridge.values():
            retained.update(e for e, _ in pairs)
    for e in sorted(retained):
        origin = next(v for v in VIEWS if v in inp.views[e])
        if not inp.anchors[e]:
            together(inp.edges[e], origin, e, "pure")
        else:
            active.append((origin, e, mask(inp.anchors[e]), mask(inp.edges[e])))
    path = folder / f"all18-{condition}-{level}.tsv.gz"
    for r in rows(path):
        if r["status"] != "none":
            continue
        k = r["target"]
        i, j = tree.order[k]
        target = mask(anchors[i:j])
        yes, no = target, focal ^ target
        p = [(yes, "target", k, "anchor_in")]
        n = [(no, "target", k, "anchor_out")]
        equal = []
        for v, e, c, m in active:
            if c == target:
                equal.append((m, v, e))
            elif not c & target:
                no |= m
                n.append((m, v, e, "disjoint"))
            elif not c & ~target:
                yes |= m
                p.append((m, v, e, "smaller"))
            elif not target & ~c:
                no |= full ^ m
                n.append((full ^ m, v, e, "larger"))
            else:
                raise ValueError(("unfiltered cluster", k, e))
        sequence = []
        if yes & no:
            hit = yes & no
            root = end = (hit & -hit).bit_length() - 1
        else:
            queue = deque(z for z in inp.all if (yes >> z) & 1)
            seen = dict.fromkeys(queue)
            while queue:
                x = queue.popleft()
                if (no >> x) & 1:
                    end = x
                    break
                neighbours = list(adjacency[x])
                for m, v, e in equal.copy():
                    if not (m >> x) & 1:
                        neighbours.append((inp.edges[e], v, e, "equal"))
                        equal.remove((m, v, e))
                for group, v, e, role in neighbours:
                    for y in group:
                        if y not in seen:
                            seen[y] = (x, v, e, role)
                            queue.append(y)
            else:
                raise ValueError(("no certificate", k))
            root = end
            while seen[root] is not None:
                x, v, e, role = seen[root]
                sequence.append((x, root, v, e, role))
                root = x
            sequence.reverse()

        def endpoint(vertex, choices):
            v, e, role = next(
                (v, e, role) for m, v, e, role in choices if m >> vertex & 1
            )
            return vertex, vertex, v, e, role

        steps = [endpoint(root, p), *sequence, endpoint(end, n)]
        for index, (x, y, v, e, role) in enumerate(steps):
            yield [
                level,
                condition,
                k,
                r["node"],
                len(sequence),
                index,
                name(x),
                name(y),
                role,
                v,
                e,
            ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--registry", type=Path, default=Path("study/registry/inputs"))
    args = parser.parse_args()
    inp = Input(args.registry)
    with (args.folder / "certificates.tsv").open(
        "w", encoding="ascii", newline=""
    ) as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        out(
            [
                "level",
                "condition",
                "target",
                "node",
                "hops",
                "step",
                "from",
                "to",
                "rule",
                "origin",
                "reference",
            ]
        )
        for level in LEVELS:
            tree = Targets(inp, args.results / (level + ".tsv.gz"))
            for c in (2, 1):
                count = Counter()
                for row in conflicts(inp, tree, level, c, args.folder):
                    if row[5] == 0:
                        count[row[4]] += 1
                    out(row)
                print(level, c, "certificates", dict(count), flush=True)


if __name__ == "__main__":
    main()
