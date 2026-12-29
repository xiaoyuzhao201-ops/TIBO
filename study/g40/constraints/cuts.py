"""g40-zero-cuts-r1. Minimum relaxation of distinct empty-projection edges."""

import argparse
import itertools
from collections import Counter, defaultdict, deque
from pathlib import Path

from .history import HERE, LAYERS, Universe, check, exact, items, read
from .storage import Tables, destination
from .zero_projection import Omit

START, STOP = "+", "-"


def walk(capacity):
    """BFS with integral residuals, retaining the reachable side on failure."""
    todo = deque([START])
    prev = {START: None}
    while todo:
        u = todo.popleft()
        for v, f in capacity[u].items():
            if f <= 0 or v in prev:
                continue
            prev[v] = u
            if v == STOP:
                route = [STOP]
                while route[-1] != START:
                    route.append(prev[route[-1]])
                return route[::-1], None
            todo.append(v)
    return None, set(prev)


def minimum(positive, negative, arrows, edges, keep=None):
    """A hyperedge costs one if and only if it is split, regardless of size."""
    hard = len(edges) + 1
    cap = defaultdict(dict)
    cap[START] = {}
    cap[STOP] = {}

    def arc(x, y, weight=hard):
        cap[x][y] = weight
        cap[y].setdefault(x, 0)

    for i in sorted(positive):
        arc(START, i)
    for i in sorted(negative):
        arc(i, STOP)
    for x, y in sorted(arrows):
        arc(x, y)
    for label, ids in sorted(edges.items()):
        a, b = (label, 0), (label, 1)
        arc(a, b, hard if label == keep else 1)
        for i in ids:
            arc(i, a)
            arc(b, i)
    residual = {i: d.copy() for i, d in cap.items()}
    flow = 0
    while True:
        route, side = walk(residual)
        if not route:
            break
        arcs = list(itertools.pairwise(route))
        delta = min(residual[x][y] for x, y in arcs)
        flow += delta
        if flow >= hard:
            return None
        for x, y in arcs:
            residual[x][y] -= delta
            residual[y][x] += delta
    cut = tuple(
        sorted(
            label for label in edges if (label, 0) in side and (label, 1) not in side
        )
    )
    check(len(cut) == flow and keep not in cut, ("inconsistent cut", cut, flow))
    # Decompose the final integral flow. Augmentation paths themselves
    # may cancel each other and are not certificates of the lower bound.
    net = {x: {y: w - residual[x][y] for y, w in row.items()} for x, row in cap.items()}
    proof = []
    for _ in range(flow):
        route, _ = walk(net)
        check(route, "missing path")
        proof.append(route[1:-1])
        for x, y in itertools.pairwise(route):
            net[x][y] -= 1
    return {i for i in side if isinstance(i, int)}, cut, proof


def project(scan, node):
    """Project the hard constraints onto units touching any empty edge.

    The hard rules are constants or one-antecedent implications. The union
    of their singleton positive closures is itself closed, so it suffices to
    keep all pairwise consequences between the remaining variables.
    """
    lo, hi, eq, anchors = scan.limits(node)
    ways, small, big = exact(lo, hi, eq)
    if not ways:
        return 0, None
    active = sorted(set().union(*scan.pure.values()))
    pos = {i for i in active if small & (1 << i)}
    neg = {i for i in active if not big & (1 << i)}
    free = sorted(set(active) - pos - neg)
    arrows = set()
    for i in free:
        m = scan.force(lo | (1 << i), hi, eq)
        check(m is not None, ("hard singleton", node, i))
        arrows.update((i, j) for j in free if i != j and m & (1 << j))
    return ways, ((pos, neg, arrows, scan.pure), (lo, hi, eq, anchors))


def certify(scan, node, params, answer):
    graph, hard = params
    pos, neg, arrows, edges = graph
    lo, hi, eq, anchors = hard
    selected, cut, proof = answer
    chosen = sum(1 << i for i in selected)
    mask = scan.force(lo | chosen, hi, eq)
    check(mask is not None, ("no extension", node))
    used = {i for ids in edges.values() for i in ids if mask & (1 << i)}
    check(used == selected, ("extra unit", node))
    broken = {
        label for label, ids in edges.items() if len({i in used for i in ids}) > 1
    }
    check(set(cut) == broken and len(proof) == len(broken), ("witness cost", node))
    paths = []
    seen = set()
    for index, route in enumerate(proof, 1):
        check(route[0] in pos and route[-1] in neg, ("invalid endpoints", node))
        j = 0
        units = [scan.keys[route[0]]]
        steps = []
        while j + 1 < len(route):
            x, y = route[j : j + 2]
            if isinstance(y, tuple):
                label = y[0]
                check(
                    label not in seen
                    and route[j + 1 : j + 3] == [(label, 0), (label, 1)],
                    ("reused branch", node, label),
                )
                seen.add(label)
                z = route[j + 3]
                check(
                    x in edges[label] and z in edges[label],
                    ("branch incidence", node, label),
                )
                j += 3
                steps.append(label)
            else:
                check(
                    (x, y) in arrows
                    and scan.force(lo | (1 << x), hi & ~(1 << y), eq) is None,
                    ("hard implication", node, x, y),
                )
                steps.append("hard")
                j += 1
            units.append(scan.keys[route[j]])
        check(len(set(steps) & broken) == 1, ("obstruction path", node, index))
        paths.append((index, ",".join(units), ",".join(steps)))
    return scan.witness(node, mask, anchors), paths


def run(study, output):
    destination(output)
    tables = Tables(HERE / "cuts", output)
    u = Universe(study)
    scan = Omit(u)
    base = list(read(study / "g40/constraints/zero/omissions.tsv"))
    cases = []
    certificates = []
    alternatives = []
    summary = []
    for layer in LAYERS:
        relevant = [r for r in base if r["layer"] == layer]
        scan.prepare(layer, [(layer, r["node"]) for r in relevant])
        hist = Counter()
        for row in relevant:
            node = row["node"]
            ways, params = project(scan, node)
            check(ways == int(row["ways_without_empty"]), ("hard consistency", node))
            if not ways:
                cases.append(
                    (layer, node, "hard_conflict", "", "", "", "", "", "", "", "")
                )
                hist["hard_conflict", ""] += 1
                continue
            result = minimum(*params[0])
            check(result is not None and result[1], ("not an obstruction", node))
            witness, paths = certify(scan, node, params, result)
            certificates.extend((layer, node, *r) for r in paths)
            chosen = result[1]
            singles = items(row["single_rescues"])
            check(
                bool(singles) == (len(chosen) == 1)
                and (not singles or chosen[0] in singles),
                ("single omission disagreement", node),
            )
            required = []
            for label in chosen:
                other = minimum(*params[0], keep=label)
                cost = "" if other is None else len(other[1])
                check(cost == "" or cost >= len(chosen), ("invalid alternative", node))
                if cost != len(chosen):
                    required.append(label)
                    alternatives.append((layer, node, label, 1, cost, "", "", ""))
                else:
                    other_set, _ = certify(scan, node, params, other)
                    alternatives.append(
                        (
                            layer,
                            node,
                            label,
                            0,
                            cost,
                            ",".join(other[1]),
                            other_set[0],
                            other_set[-1],
                        )
                    )
            unique = int(len(required) == len(chosen))
            if singles:
                check(
                    bool(unique) == (len(singles) == 1),
                    ("single omission uniqueness", node),
                )
            cases.append(
                (
                    layer,
                    node,
                    "recovered",
                    len(chosen),
                    ",".join(chosen),
                    ",".join(required),
                    unique,
                    *witness,
                )
            )
            hist[str(len(chosen)), str(unique)] += 1
        summary.extend((layer, *k, n) for k, n in sorted(hist.items()))
    tables.table(
        "minimum.tsv",
        "layer node status cost removed required unique_removal witness units records extras",
        cases,
    )
    tables.table("paths.tsv", "layer node path units edges", certificates)
    tables.table(
        "alternatives.tsv",
        "layer node keep mandatory min_when_kept alternative witness extras",
        alternatives,
    )
    tables.table("summary.tsv", "layer cost unique_removal targets", summary)
    tables.table("manifest.tsv", "file rows sha256", tables.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.study, args.out)
