"""G35 × G36. Count the same ordered four leaves on five to seven published trees."""

from collections import Counter, defaultdict

from .grass_counts import WORDS, margins, unpack
from .kew_prior import expand
from .quartet_rows import direction, integers, leaves
from .validate import require
from .window_counts import exact

GRASS = ("main", "strict", "reduced")
MODES = ("34", "134", "234", "1234")


def directions(tree, fixed, exterior):
    """Linear time for three fixed leaves and all choices of the fourth, by tree distances."""
    adjacency = defaultdict(list)

    def build(node):
        if isinstance(node, int):
            require(node > 0 and node not in adjacency, "repeated or invalid leaf")
            return node
        parent = -len(adjacency) - 1
        adjacency[parent] = []
        for child in node:
            tip = build(child)
            adjacency[parent].append(tip)
            adjacency[tip].append(parent)
        return parent

    build(tree)
    paths = {}
    for source in fixed:
        dist = {source: 0}
        stack = [source]
        while stack:
            s = stack.pop()
            for other in adjacency[s]:
                if other not in dist:
                    dist[other] = dist[s] + 1
                    stack.append(other)
        paths[source] = dist
    require(set(exterior) <= set(paths[fixed[0]]), "unobserved exterior")
    return {d: WORDS[direction(paths, *fixed, d)] for d in exterior}


def joint_rows(test, gene, fixed, exterior, trees, missing, base, limits):
    sides = (*GRASS, "1", "2", "3", "4")
    tips = {k: leaves(trees[k]) for k in sides}
    observed = {
        k: directions(trees[k], fixed, exterior & tips[k]) if set(fixed) <= tips[k] else {}
        for k in sides
    }
    for mode in MODES:
        panels = (*GRASS, *mode)
        pool = set.intersection(*(set(tips[k]) for k in panels))
        groups = [int(v in pool) for v in fixed]
        out = sorted(pool & exterior)
        n = len(out) if all(groups) else 0
        words = ["".join(observed[k][d] for k in panels) for d in out[:n]]
        cells = Counter(words)
        if mode == "34":
            # Original G35 wrote 4.0 before 3.0. Here all Kew releases are chronological.
            require(
                groups + [len(out)] == [int(base[k]) for k in "xzyd"]
                and {w[:3] + w[4:] + w[3]: c for w, c in cells.items()} == unpack(base, 5),
                "five-panel intersection disagrees with G35",
            )
        else:
            projected = Counter(w[3:] for w in words)
            require(projected <= limits[mode, gene], "G36 joint count exceeded")
        yield dict(
            test=test,
            mode=mode,
            gene=gene,
            missing=",".join(k for k in mode if k in missing),
            **dict(zip("xzy", groups, strict=True)),
            d=len(out),
            n=n,
            exterior=",".join(map(str, out)),
            words=",".join(words),
            cells=",".join(f"{k}:{v}" for k, v in sorted(cells.items())),
        )


def material(files):
    pairs = {r["left"]: r for r in files.read("kew3_pair.pairs")}
    grass = {r["left"]: r for r in files.read("g35.inputs.materials")}
    earlier = defaultdict(set)
    for role, run in (("g35.inputs.materials", "run"), ("older_kew.identity.accepted", "runs")):
        for r in files.read(role):
            p = pairs[r["left"]]
            require(
                p["runs"] == r[run] and p["record"] == r["record"] and p["sample"] == r["sample"],
                "G35/G36 material correspondence",
            )
            if "version" in r:
                earlier[r["version"]].add(int(r["left"]))
    tests = {r["test"]: r for r in files.read("g35.results.questions")}
    selected = tests.keys() & {r["test"] for r in files.read("g36.results.contexts")}
    require(len(selected) == 1, "unexpected question overlap")
    test = selected.pop()
    matrix = next(r for r in files.read("g33.inputs.matrix") if r["test"] == test)
    original = expand(matrix, set(map(int, pairs)))
    represented = {int(i) for i, r in grass.items() if r["main"] == "1"}
    require(
        all(
            sorted(original[k] & represented) == list(map(int, tests[test][k].split(",")))
            for k in "xzyd"
        )
        and all(len(original[k] & represented) == 1 for k in "xzy"),
        "G35 arms do not project the shared G33 question",
    )
    fixed = tuple(int(tests[test][k]) for k in "xzy")
    exterior = original["d"] & represented
    overlap = [
        dict(
            test=test,
            role=role,
            left=i,
            record=pairs[str(i)]["record"],
            runs=pairs[str(i)]["runs"],
            grass=int(i in represented),
            k1=int(i in earlier["1.1"]),
            k2=int(i in earlier["2.1"]),
        )
        for role in "xzyd"
        for i in sorted(original[role])
    ]
    return test, fixed, exterior, overlap


def calculate(files):
    test, fixed, exterior, overlap = material(files)
    labels = {str(k).encode(): k for k in (*fixed, *exterior)}
    old = {
        r["gene"]: r
        for r in files.read("g35.counts.paired")
        if r["mode"] == "shared" and r["test"] == test
    }
    limits = {
        (r["mode"], r["gene"]): Counter(unpack({**r, "cells": r["counts"]}, len(r["mode"])))
        for r in files.read("g36.counts.windows")
        if r["test"] == test and r["mode"] in MODES
    }
    missing = defaultdict(set)
    for r in files.read("g36.inputs.ledger"):
        if r["missing_file"] == "1":
            missing[r["gene"]].add(r["version"][0])
    order = {r["gene"]: i for i, r in enumerate(files.read("maundia.loci"))}
    raw = defaultdict(dict)
    for r in files.read("g35.inputs.trees"):
        if r["gene"] in order:
            raw[r["gene"]][r["panel"]] = r["tree"].encode("ascii")
    require(
        {g for g in raw if set(raw[g]) == set(GRASS)} == set(old) and len(old) == 307,
        "expected all shared non-split grass loci",
    )
    joint = []
    votes = defaultdict(list)
    for r in files.read("g36.inputs.trees"):
        gene = r["gene"]
        if gene not in old:
            continue
        raw[gene][r["version"][0]] = r["tree"].encode("ascii")
        if len(raw[gene]) != 7:
            continue
        trees = {k: integers(body, labels) for k, body in raw.pop(gene).items()}
        for row in joint_rows(
            test, gene, fixed, exterior, trees, missing[gene], old.pop(gene), limits
        ):
            joint.append(row)
            mode = row["mode"]
            panels = (*GRASS, *mode)
            cells = unpack(row, len(panels))
            if cells:
                for key, counts in zip(panels, margins(cells, len(panels)), strict=True):
                    votes[mode, key].append((order[gene], counts))
    require(not old and len(joint) == len(MODES) * 307, "incomplete joint comparison")
    profiles = []
    for mode in MODES:
        for panel in (*GRASS, *mode):
            stats = exact(votes[mode, panel])[0]
            profiles.append(dict(test=test, mode=mode, panel=panel, **stats))
    return dict(shared=joint, profiles=profiles, overlap=overlap)
