"""G64. Account for residual G61 edges, with matched-marker and coverage controls."""

import argparse
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .boundary_scores import classify, flags
from .early_decisions import source
from .residual_counts import HOME, PANELS, STUDY, registered_samples, residual
from .systematics import ensure, rows, tsv

VERSION = "g20261228.64"
GRADES = ["n", "vote", "n0", "half0", "n1", "half1"]


def windows(base, other):
    """All additions at once. Hold common markers fixed either before or after."""
    ensure(base.keys() <= other.keys(), "missing original locus")
    return {
        "native": other,
        "scope_only": {**other, **base},
        "shares_only": {k: other[k] for k in base},
    }


def grade(data):
    votes = classify([(i, *cell) for i, cell in data.items()])
    return dict(zip(GRADES, votes, strict=True))


def compare(cell, orig):
    n, *counts = cell
    m, *old = orig
    return any(a * m != b * n for a, b in zip(counts, old, strict=True))


def endpoint(r, prefix=""):
    return tuple(r[prefix + k] for k in ("node", "block", "action"))


def edge(r):
    return endpoint(r), endpoint(r, "other_")


def filter_graph(edges, removed):
    return {(a, b) for a, b in edges if a not in removed and b not in removed}


def controls():
    actions = defaultdict(set)
    for r in rows(source(STUDY / "g61/results", "actions.tsv.gz")):
        if r["mask"] == "7" and r["window"] == "base_A":
            ensure(r["change"] == "removed", "added demand")
            actions[r["panel"]].add(endpoint(r))
    initial = defaultdict(set)
    for r in rows(STUDY / "g44/results/edges.tsv.gz"):
        if (r["layer"], r["scope"]) != ("working", "split"):
            continue
        initial[r["panel"]].add(edge(r))
    observed = defaultdict(dict)
    for r in residual():
        ensure(edge(r) not in observed[r["panel"]], "duplicate G61 edge")
        observed[r["panel"]][edge(r)] = r
    for p in initial:
        ensure(
            filter_graph(initial[p], actions[p]) == observed[p].keys(), "graph mismatch"
        )
    ensure(
        set(observed) == set(actions) == set(initial) and len(initial) == 6,
        "panel mismatch",
    )
    return observed


def profiles(out):
    all_cells = defaultdict(lambda: defaultdict(dict))
    reference = {}
    loci = {}
    for r in rows(source(HOME / "counts", "cells.tsv.gz")):
        n, b, q, m, p = (r[k] for k in ("node", "block", "question", "record", "panel"))
        pos = int(r["position"])
        ensure(loci.setdefault(pos, r["locus"]) == r["locus"], "changed ordinal")
        ident = (r["unit"], r["tip"])
        ensure(reference.setdefault(m, ident) == ident, "changed sample")
        a, c, d, u = (int(r[k]) for k in ("xz", "xy", "yz", "u"))
        total = a + c + d + u
        ensure(
            total == int(r["x"]) * int(r["z"]) * int(r["y"]) * int(r["d"]),
            "denominator",
        )
        cells = all_cells[n, b, q, m][p]
        if total:
            ensure(pos not in cells, "duplicate measured cell")
            cells[pos] = (total, a, c, d)
    inc = {
        r["record"]: r
        for r in rows(STUDY / "voucher2/incidence.tsv.gz")
        if r["record"] in reference
    }
    material = registered_samples(HOME)
    for m, (unit, tip) in sorted(reference.items()):
        r = inc[m]
        ensure(r["study"] == "nuclear" and tip == r["tip"], "incidence")
        sample = material[r["sample"]]
        fields = [
            "sample",
            "row",
            "scientific_name",
            "source",
            "accession",
            "voucher",
            "herbarium",
        ]
        out["materials"].append(
            dict(
                record=m,
                unit=unit,
                study=r["study"],
                tip=tip,
                **{k: sample[k] for k in fields},
            )
        )
    decisions = defaultdict(set)
    native = {}
    for (node, block, q, m), group in sorted(all_cells.items()):
        base = group[PANELS[0]]
        for p in PANELS:
            cur = group[p]
            key = {"panel": p, "node": node, "block": block, "question": q, "record": m}
            changed = [i for i in base if compare(cur[i], base[i])]
            added = cur.keys() - base.keys()
            ids = lambda s: ",".join(loci[i] for i in sorted(s))
            out["changes"].append(
                dict(
                    **key,
                    added=len(added),
                    changed=len(changed),
                    new_loci=ids(added),
                    changed_loci=ids(changed),
                )
            )
            for window, seq in windows(base, cur).items():
                g = grade(seq)
                fired = int(bool(flags(q, g["vote"], g["half0"], g["half1"]) & 3))
                if fired:
                    decisions[p, window, node, block, "in" if q == "I" else "out"].add(
                        m
                    )
                out["profiles"].append(dict(**key, window=window, **g, fired=fired))
                if window == "native":
                    native[p, node, block, q, m] = g
                if q == "I" and (node, block) in out["_dual"]:
                    for half in ("all", "0", "1"):
                        values = [
                            Fraction(cell[2], cell[0])
                            for i, cell in seq.items()
                            if half == "all" or i % 2 == int(half)
                        ]
                        bound = (
                            (sum(values) - max(values)) / (len(values) - 1)
                            if len(values) > 1
                            else ""
                        )
                        out["limits"].append(
                            dict(
                                **key,
                                window=window,
                                half=half,
                                n=len(values),
                                B_min=str(bound),
                            )
                        )
    for r in rows(STUDY / "g44/results/sources.tsv.gz"):
        k = tuple(r[f] for f in ("source_panel", "node", "block", "question", "record"))
        if k in native:
            ensure(all(str(native[k][f]) == r[f] for f in GRADES), "G44 grade mismatch")
    return decisions


def assemble():
    graph = controls()
    out = defaultdict(list)
    out["_dual"] = {
        a[:2] for pairs in graph.values() for a, b in pairs if a[:2] == b[:2]
    }
    decisions = profiles(out)
    for p, pairs in graph.items():
        dual = {a[:2] for a, b in pairs if a[:2] == b[:2]}

        def remove(*actions, pairs=pairs, dual=dual):
            return len(filter_graph(pairs, {(*v, a) for v in dual for a in actions}))

        def direct(a, p=p):
            return decisions[p, "native", *a]

        same = 0
        for (a, b), r in sorted(pairs.items()):
            ensure(direct(a) and direct(b), "missing direct evidence")
            common = direct(a) & direct(b)
            same += bool(common)
            out["edges"].append(
                dict(
                    **r,
                    records=",".join(sorted(direct(a))),
                    other_records=",".join(sorted(direct(b))),
                    shared=",".join(sorted(common)),
                )
            )
        out["summary"].append(
            {
                "panel": p,
                "pairs": len(pairs),
                "dual": len(dual),
                "shared": same,
                "drop_in": remove("in"),
                "drop_out": remove("out"),
                "drop_both": remove("in", "out"),
            }
        )
    for p in PANELS:
        for node, block in sorted(out["_dual"]):
            for w in ("native", "scope_only", "shares_only"):
                a, b = (decisions[p, w, node, block, x] for x in ("in", "out"))
                out["variables"].append(
                    {
                        "panel": p,
                        "node": node,
                        "block": block,
                        "window": w,
                        "dual": int(bool(a and b)),
                        "include": ",".join(sorted(a)),
                        "exclude": ",".join(sorted(b)),
                        "shared": ",".join(sorted(a & b)),
                    }
                )
    del out["_dual"]
    for key in ("summary", "variables", "materials", "changes", "profiles", "limits"):
        out[key + ".tsv"] = tsv(out.pop(key))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(deliver(args.out or HOME / "results", assemble(), args.out is None))
