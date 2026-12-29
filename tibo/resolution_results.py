"""G62. Compare hard placements with complete sets and counts of binary-tree optima."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .character import RATES, ROOTS, compact
from .early_decisions import source
from .histories import load
from .placement_input import STUDY, products
from .placement_results import PRIMARY, TREATMENTS, observations
from .placement_results import RESULTS as G42
from .reference_histories import RESULTS as G57
from .reference_histories import bundle
from .resolution_domains import degree_census, enumerate_trees
from .resolution_layouts import distribution
from .resolution_unique import distinct, merge
from .resolution_witness import skeleton, witness
from .systematics import dump, ensure, rows, tsv

VERSION = "g20261227.62"
HOME = STUDY / "g62"
RESULTS = HOME / "results"


def spaces():
    """Each nonempty withdrawal class denotes the exact G57 local geometry."""
    seen = {}
    for (p, l, policy), r, s, v in products():
        if p == "g40":
            seen[l] = s.geometry()
        yield (p, l, ""), [s]
    for l, rep, tree, parts in bundle():
        if rep:
            yield ("g40", l, rep), parts
        else:
            ensure([s.geometry() for s in parts] == [seen[l]], "different reference baseline")


def frozen():
    old = defaultdict(Counter)
    for folder, table in ((G42, "spectrum"), (G57, "full")):
        for r in rows(source(folder, table + ".tsv.gz")):
            if r.get("mode", "complete") != "complete" or (
                folder == G57 and not r["representative"]
            ):
                continue
            key = (
                r.get("panel", "g40"),
                r["layer"],
                r.get("representative", ""),
                r["treatment"],
                r["root"],
                r["cost"],
            )
            old[key][int(r["score"]), r["optima"]] += int(r["placements"])
    return old


def collect(parts, obs, cost):
    """Sum only over disjoint regions, preserving one placement for each class."""
    masses = {r: Counter() for r in ROOTS}
    permissions = {r: Counter() for r in ROOTS}
    constructive = {}
    reachable = {}
    peak = 0
    for j, s in enumerate(parts):
        trees, _, t = enumerate_trees(s, obs, cost)
        positions, p = distribution(s, obs, cost)
        peak = max(peak, p, t)
        for root in ROOTS:
            for key, (n, i) in trees[root].items():
                masses[root][key] += n
                constructive.setdefault((root, key), (j, i))
            for item, (n, i) in positions[root].items():
                permissions[root][item] += n
                reachable.setdefault((root, item), (j, i))
    return masses, permissions, constructive, reachable, peak


def summary(tree, pairs, layout, original):
    ensure(tree.keys() == pairs.keys() and tree <= pairs, "wrong canonical support")
    hard = Counter()
    admits = Counter()
    same = contains = guaranteed = 0
    all_vectors = set()
    for (base, options), number in layout.items():
        hard[base[0], compact(base[1])] += number
        if base in options:
            contains += number
        if all(x == base for x in options):
            same += number
        if all(set(v) & set(base[1]) for n, v in options):
            guaranteed += number
        admits.update({r: number for r in options})
        all_vectors.update(z for n, v in options for z in v)
    ensure(
        hard == original and tree.keys() == admits.keys(),
        "wrong hard controls or missing binary outcome",
    )
    vectors = {v for n, vals in tree for v in vals}
    ensure(vectors == all_vectors, "mismatched directions")
    return admits, dict(
        placements=sum(layout.values()),
        pairs=sum(pairs.values()),
        trees=sum(tree.values()),
        layout_classes=len(layout),
        tree_classes=len(tree),
        hard_classes=len(hard),
        hard_min=min(k for k, v in hard),
        hard_max=max(k for k, v in hard),
        min_score=min(k for k, v in tree),
        max_score=max(k for k, v in tree),
        min_gain=min(g for k, g, l in vectors),
        max_gain=max(g for k, g, l in vectors),
        one_gain_pairs=sum(n for (k, v), n in pairs.items() if any(g == 1 for s, g, l in v)),
        one_gain_trees=sum(n for (k, v), n in tree.items() if any(g == 1 for s, g, l in v)),
        one_gain_layouts=sum(
            n for (base, opts), n in layout.items() if any(g == 1 for k, v in opts for s, g, l in v)
        ),
        hard_attainable=contains,
        hard_constant=same,
        hard_shared=guaranteed,
    )


def identity(obj):
    return "v62-" + sha256(obj.encode()).hexdigest()[:20]


def signature(items, library):
    text = ";".join(str(v) + ":" + compact(ops) for v, ops in items)
    key = identity(text)
    ensure(library.setdefault(key, text) == text, "reachability identity collision")
    return key


def calculate(chen):
    samples = load(chen)
    old = frozen()
    out = defaultdict(list)
    groups = {}
    trees = {}
    counts = {}
    for tag, parts in spaces():
        panel, l, rep = tag
        header = dict(panel=panel, layer=l, representative=rep)
        nlayouts = sum(s.count for s in parts)
        union = merge(parts)
        ntrees = distinct(union, {}, "1:1", True)
        npairs = 0
        for j, s in enumerate(parts):
            if s.geometry() not in counts:
                counts[s.geometry()] = degree_census(s)
            size = counts[s.geometry()]
            npairs += size
            out["regions"].append(dict(**header, part=j, placements=s.count, pairs=size))
        for t in TREATMENTS:
            obs = observations(samples["g28_" + l], t)
            for cost in RATES:
                hist, layout, examples, choices, peak = collect(parts, obs, cost)
                labeled = distinct(union, obs, cost)
                for root in ROOTS:
                    attr = dict(**header, treatment=t, root=root, cost=cost)
                    key = (*tag, t, root, cost)
                    supported, stats = summary(
                        labeled[root], hist[root], layout[root], old.pop(key)
                    )
                    ensure(
                        (stats["placements"], stats["trees"], stats["pairs"])
                        == (nlayouts, ntrees, npairs),
                        "wrong tree or layout denominator",
                    )
                    out["summary"].append(dict(**attr, **stats, peak=peak))
                    primary = (t, root, cost) == PRIMARY
                    if primary:
                        out["primary.tsv"].append(dict(**attr, **stats))
                    proof = {}
                    for result, total in sorted(hist[root].items()):
                        value, options = result
                        j, num = examples[root, result]
                        ex = ""
                        if primary:
                            if (j, num) not in proof:
                                proof[j, num] = skeleton(parts[j], obs, cost, num)
                            text = witness(*proof[j, num], obs, cost, root, result)
                            ex = "t62-" + sha256(text.encode()).hexdigest()[:20]
                            ensure(trees.setdefault(ex, text) == text, "tree name collision")
                        out["spectrum"].append(
                            dict(
                                **attr,
                                score=value,
                                optima=compact(options),
                                trees=labeled[root][result],
                                pairs=total,
                                admits=supported[result],
                                part=j,
                                placement=num,
                                tree=ex,
                            )
                        )
                    for item, total in sorted(layout[root].items()):
                        (hard, options), possible = item
                        j, num = choices[root, item]
                        out["layouts"].append(
                            dict(
                                **attr,
                                score=hard,
                                optima=compact(options),
                                reachable=signature(possible, groups),
                                placements=total,
                                part=j,
                                placement=num,
                            )
                        )
        print(*tag, len(out["spectrum"]), len(out["layouts"]), len(trees), flush=True)
    ensure(not old, "unused G42 or G57 distributions")
    for k, text in sorted(groups.items()):
        out["classes"].append(dict(id=k, values=text))
    for k, text in sorted(trees.items()):
        out["examples"].append(dict(id=k, newick=text, sha256=sha256(text.encode()).hexdigest()))
    meta = dump(dict(version=VERSION, rows={k: len(v) for k, v in out.items()}))
    return {(k if k.endswith(".tsv") else k + ".tsv.gz"): tsv(v) for k, v in out.items()} | {
        "summary.json": meta
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or RESULTS, calculate(a.chen), not a.out))
