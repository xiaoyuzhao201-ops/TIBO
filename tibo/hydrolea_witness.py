"""G38 positive integer cells with actual, checkable five-tip projections."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_counts import WORDS, Questions, source_tables
from .grass_trees import Forks, indices
from .hydrolea_counts import BOTH, STATES, decode
from .hydrolea_input import CELLS, HOME, MODELS, Design, K, Z
from .published_panels import numerical
from .quartet_rows import direction, distances, encode, integers, leaves
from .registry import verify_files
from .systematics import dump, ensure, rows, tsv

OUTPUT = HOME / "witnesses"


def requests():
    """First measured gene for every observed transition of each primary view and question."""
    verify_files(CELLS, ("summary.json", "switches.tsv.gz"))
    targets = defaultdict(dict)
    seen = set()
    for r in rows(CELLS / "switches.tsv.gz"):
        if r["scope"] not in BOTH or not r["joint"]:
            continue
        for word, val in zip(STATES, decode(r)[13:]):
            key = (r["scope"], r["version"], r["test"], word)
            if val and key not in seen:
                targets[r["gene"]][key] = val
                seen.add(key)
    return targets


def choose(model, arms, pending):
    """Use three paths and branch masks. Never extrapolate a positive witness from two margins."""
    mask = sum(1 << t for t in arms["d"])
    todo = {(WORDS.index(w[0]), WORDS.index(w[1])) for w in pending}
    for x, y in product(arms["x"], arms["y"]):
        a, b = (model.directions(x, z, y, mask) for z in Z)
        for i, j in sorted(todo):
            if hit := a[i] & b[j]:
                yield WORDS[i] + WORDS[j], (x, y, next(indices(hit)))
                todo.remove((i, j))
        if not todo:
            return
    ensure(not todo, "positive cell has no representative")


def exemplar(raw, coding, reverse, word, triple):
    x, y, d = triple
    wanted = {*triple, *Z}
    labels = {str(reverse[k]).encode("ascii"): k for k in wanted}
    tree = integers(raw, labels)
    ensure(leaves(tree) == wanted, "missing five-tip leaf")
    matrix = distances(tree)
    ensure(
        word == "".join(WORDS[direction(matrix, x, z, y, d)] for z in Z), "induced tree mismatch"
    )
    ensure(all(coding[reverse[k]] == k for k in wanted), "ambiguous mapping")
    return encode(tree)


def run(trees, folder=OUTPUT, verify=True):
    design = Design()
    q = Questions()
    todo = requests()
    names = (*K, MODELS[2])
    maps = {v: {str(k).encode(): i for k, i in design.coding[v].items()} for v in names}
    reverse = {v: {val: key for key, val in design.coding[v].items()} for v in names}
    examples = []
    for (gene, pack), (key, tree) in zip(
        source_tables(), numerical(trees, "z24-loci"), strict=True
    ):
        ensure(gene == key, "locus mismatch")
        if gene not in todo:
            continue
        raw = {v: pack[v][0] for v in K}
        raw[names[-1]] = tree
        models = {v: Forks(integers(raw[v], maps[v])) for v in names}
        groups = defaultdict(dict)
        for (band, v, test, w), n in todo.pop(gene).items():
            groups[band, v, test][w] = n
        for (band, v, test), wanted in sorted(groups.items()):
            pool = models[K[0]].pool & models[K[1]].pool
            if band != BOTH[0]:
                pool &= models[names[-1]].pool
            visible = set(indices(pool))
            arms = {k: sorted(a & visible) for k, a in design.sets[test].items()}
            ensure(tuple(arms["z"]) == Z, "incomplete Z pair")
            for word, triple in choose(models[v], arms, wanted):
                witness = exemplar(raw[v], design.coding[v], reverse[v], word, triple)
                tips = dict(zip(("x", "y", "d"), triple), z1=Z[0], z2=Z[1])
                examples.append(
                    dict(
                        scope=band,
                        version=v,
                        test=test,
                        gene=gene,
                        word=word,
                        n=wanted[word],
                        **tips,
                        **{k + "_run": q.pairs[t]["runs"] for k, t in tips.items()},
                        **{k + "_z24": reverse[names[-1]].get(t, "") for k, t in tips.items()},
                        tree=witness,
                    )
                )
    ensure(not todo, "lost representative")
    return deliver(
        folder,
        {
            "examples.tsv": tsv(examples),
            "summary.json": dump(
                {"examples": len(examples), "cells": dict(Counter(r["word"] for r in examples))}
            ),
        },
        verify,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trees", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(run(a.trees, a.out or OUTPUT, a.out is None))
