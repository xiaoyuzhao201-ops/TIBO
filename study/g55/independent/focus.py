"""Post hoc G55 audit: direct four-point counts on the only retained adverse case."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from study.g50.independent.count import STUDY, panels, require, rows
from tibo.benchmark import deliver
from tibo.optional_scores import HALVES, classify
from tibo.published_panels import numerical
from tibo.quartet_rows import direction, integers

from .witness import CASES

AUDIT = CASES.parent / "focus"
NODE = "i10-n09385"
PANEL = "z24-loci"


def paths(raw, core):
    # Only the five local leaves need rows of the distance matrix. A nested
    # tuple is never used as a node label. Negative labels denote vertices.
    graph = defaultdict(list)
    todo = [(integers(raw), None)]
    counter = 0
    while todo:
        node, parent = todo.pop()
        if isinstance(node, int):
            v = node
        else:
            counter -= 1
            v = counter
            todo.extend((child, v) for child in node)
        if parent is not None:
            graph[v].append(parent)
            graph[parent].append(v)
    d = {}
    for tip in graph.keys() & core:
        distance = {}
        stack = [(tip, None, 0)]
        while stack:
            node, last, k = stack.pop()
            if node > 0:
                distance[node] = k
            stack.extend((x, node, k + 1) for x in graph[node] if x != last)
        d[tip] = distance
    return d


def counts(d, arms):
    v = Counter(direction(d, *quartet) for quartet in product(*arms))
    return tuple(v[j] for j in range(4))


def compare(trees):
    selected = [
        r for r in rows(CASES / "cases.tsv.gz") if r["working"] == "1" or r["strict"] == "1"
    ]
    require(
        len(selected) == 1 and selected[0]["node"] == NODE and selected[0]["case"] == "204",
        "retained cases",
    )
    raw_cases = {
        int(r["position"]): r for r in rows(CASES / "markers.tsv.gz") if r["case"] == "204"
    }
    for p, ref, groups, tips, _ in panels(complement=True):
        if p != PANEL:
            require(not any(groups[NODE][:3]), "unexpected comparison coverage")
            continue
        e = tips[selected[0]["unit"]]
        left, right, c, _ = groups[NODE]
        require(
            set(left) == {167} and set(right) == {164, 165, 166} and set(c) == {163} and e == 164,
            "focus arms",
        )
        core = set(left + right + c)
        runs = {
            (int(r["left"]), int(r["right"]))
            for r in rows(STUDY / "g27/g23/inputs/matching.tsv.gz")
            if r["policy"] == "literal_runs" and r["peer"] == "nuclear"
        }
        require({(k, v) for k, v in ref.items() if v in core} <= runs, "run identity")
        outside = set(ref.values()) - core
    results = []
    inputs = defaultdict(list)
    for i, (gene, tree) in enumerate(numerical(trees, PANEL)):
        r = raw_cases[i]
        require(r["locus"] == gene, "marker id")
        if not all(int(r[k]) for k in "elrcd"):
            if sum(int(r["o" + k]) for k in "ABCU"):
                inputs["outside_shared_set"].append(
                    (i, gene, tuple(int(r["o" + k]) for k in "ABCU"))
                )
            continue
        d = paths(tree, core)
        require(d.keys() == core, "incomplete local coverage")
        far = outside & d[164].keys()
        require((len(far), 1, 2, 1) == tuple(int(r[k]) for k in "dlrc"), "G55 coverage")
        left = counts(d, ([164], [167], [163], far))
        right = counts(d, ([164], [165, 166], [163], far))
        outer = tuple(x + y for x, y in zip(left, right, strict=True))
        inner = counts(d, ([167], [165, 166], [164], [163]))
        for q, v in (("o", outer), ("i", inner)):
            require(v == tuple(int(r[q + k]) for k in "ABCU"), "four-point mismatch")
        item = {"position": i, "locus": gene, "d": len(far)}
        for label, v in (("L", left), ("R", right), ("O", outer), ("I", inner)):
            inputs[label].append((i, gene, v))
            item.update({label + k: z for k, z in zip("ABCU", v, strict=True)})
        results.append(item)
    require(len(results) == 25 and len(inputs["outside_shared_set"]) == 150, "marker counts")
    scores = []
    for label, items in inputs.items():
        _, parts = classify(items)
        for subset, summary in zip(HALVES, parts, strict=True):
            scores.append({"group": label, "subset": subset, **summary})
    return results, scores


def history():
    by_node = {
        r["node"]: {"node": r["node"], "working": r["working"], "strict": r["strict"]}
        for r in rows(CASES / "cases.tsv.gz")
    }
    for source, prefix, names in (
        ("g27/g23/inputs/candidates", "g10", "gate q1"),
        ("g27/g23/results/decisions", "g23", "working reason comparisons counter"),
        ("g27/g24/results/decisions", "g24", "working kew main reason"),
        ("g27/g25/results/decisions", "g25", "working main"),
        ("g31/results/decisions", "g31", "M S N N_working"),
    ):
        seen = set()
        for r in rows(STUDY / (source + ".tsv.gz")):
            n = r["node"]
            if n in by_node:
                require(n not in seen, "history duplicate")
                seen.add(n)
                by_node[n].update({prefix + "_" + f: r[f] for f in names.split()})
        require(seen == by_node.keys(), "missing G55 history")
    return [by_node[n] for n in sorted(by_node)]


def run(trees, out=None):
    joint, scores = compare(trees)
    return deliver(
        out or AUDIT, {"markers": joint, "scores": scores, "history": history()}, out is None
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
