"""Reassess the independent G39 cells using integer common denominators."""

import argparse
import sys
from collections import Counter, defaultdict
from itertools import groupby
from math import lcm, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import NODE, PANELS, A, register, rows, signature, tests, write_table

PRIMARY = PANELS[:2]


def require(value, message):
    if not value:
        raise ValueError(message)


def judge(vectors):
    n = len(vectors)
    if n < 2:
        return "single" if n else "missing"
    totals = [sum(v) for v in vectors]
    common = lcm(*totals)
    scores = [0] * 3
    peak = [0] * 3
    for v, total in zip(vectors, totals, strict=True):
        for i in range(3):
            amount = v[i] * (common // total)
            scores[i] += amount
            peak[i] = max(peak[i], amount)
    major = [i for i in range(3) if 2 * (scores[i] - peak[i]) > common * (n - 1)]
    require(len(major) < 2, "nonunique majority")
    return "ABC"[major[0]] if major else "mixed"


def summarize(mask, table):
    all_rows = [v for i, v in enumerate(table) if i in mask]
    even = [v for i, v in enumerate(table) if i in mask and not i % 2]
    odd = [v for i, v in enumerate(table) if i in mask and i % 2]
    whole, left, right = map(judge, (all_rows, even, odd))
    hard = whole if whole in ("A", "B", "C") and whole == left == right else ""
    return len(all_rows), whole, len(even), left, len(odd), right, hard


def grade(study, out, refs, focal):
    constraints = defaultdict(lambda: defaultdict(set))
    count = 0
    headings = "panel question unit window n vote n_even even n_odd odd unanimous"
    with write_table(out / "grades.tsv.gz", headings) as put:
        groups = groupby(rows(out / "cells.tsv.gz"), key=lambda r: r["panel"])
        for expected, (panel, cells) in zip(PANELS, groups, strict=True):
            require(panel == expected, "wrong panel order")
            peer, queries = tests(panel, refs)
            source = focal[peer]
            data = defaultdict(list)
            order = []
            for gene, subset in groupby(cells, key=lambda r: r["locus"]):
                require(gene not in order, "repeated locus")
                order.append(gene)
                for cell in subset:
                    q, u = cell["question"], cell["unit"]
                    require(
                        q in queries
                        and cell["node"] == NODE
                        and source[u] == (cell["record"], int(cell["tip"])),
                        "mismatched question",
                    )
                    values = tuple(int(cell[k]) for k in ("xz", "xy", "yz", "u"))
                    require(
                        sum(values) == prod(int(cell[k]) for k in "xzyd") and min(values) >= 0,
                        "denominator",
                    )
                    data[q, u].append(values)
                    require(len(data[q, u]) == len(order), "duplicate or missing cell")
                    count += 1
            require(len(order) == (353 if peer == "nuclear" else 410), "locus count")
            for u in sorted(source):
                use = {q: {i for i, v in enumerate(data[q, u]) if sum(v)} for q in queries}
                for q in queries:
                    require(len(data[q, u]) == len(order), "missing cell")
                    n, v, m, x, p, y, hard = summarize(use[q], data[q, u])
                    put((panel, q, u, "own", n, v, m, x, p, y, hard))
                    if q not in ("O", "I"):
                        continue
                    put((panel, q, u, "joint", *summarize(use["O"] & use["I"], data[q, u])))
                    if panel in PRIMARY:
                        for policy, grade in (("split", hard), ("full", v)):
                            if grade in ("B", "C"):
                                constraints[policy, u][q].add(panel + "-" + grade)
    require(count == 848790, "cell count")
    return constraints


def bounds(study, out, blocks, choices, constraints):
    root = study / "g28/results"
    members = {r["unit"]: r["records"].split(",") for r in rows(root / "units.tsv.gz")}
    anchors = {
        r["record"]
        for r in rows(study / "voucher2/incidence.tsv.gz")
        if r["study"] == "kew4" and int(r["tip"]) in A
    }
    core = {u for u, m in members.items() if set(m) & anchors}
    bands = {r["key"]: set(filter(None, r["units"].split(","))) for r in rows(root / "sets.tsv.gz")}
    claims = {r["layer"]: r for r in rows(root / "claims.tsv.gz") if r["node"] == NODE}

    def label(units):
        return "tbg" + signature(r for u in units for r in members[u])

    with (
        write_table(out / "members.tsv.gz", "layer policy unit block O I block_status") as put,
        write_table(
            out / "bounds.tsv.gz",
            "layer policy treatment in_blocks out_blocks conflict_blocks undirected_blocks ways n_low n_high low high fixed_362",
        ) as summary,
    ):
        for layer in ("working", "strict"):
            claim = claims[layer]
            low = core | bands[claim["bands"].split("/")[0]]
            optional = choices[layer]
            require(
                len(low) == 362
                and label(low) == claim["low"]
                and label(low | optional) == claim["high"],
                "G28 boundary",
            )
            n_blocks = len({blocks[u] for u in optional})
            require(1 << n_blocks == int(claim["ways"]), "optional blocks not independent")
            for policy in ("split", "full"):
                evidence = defaultdict(set)
                for u in optional:
                    evidence[blocks[u]].update(constraints[policy, u].keys())
                state = {
                    b: (
                        "conflict"
                        if len(e) == 2
                        else "out"
                        if "O" in e
                        else "in"
                        if "I" in e
                        else "free"
                    )
                    for b, e in evidence.items()
                }
                for u in sorted(optional):
                    details = constraints[policy, u]
                    put(
                        (
                            layer,
                            policy,
                            u,
                            blocks[u],
                            ",".join(sorted(details.get("O", ()))),
                            ",".join(sorted(details.get("I", ()))),
                            state[blocks[u]],
                        )
                    )
                freq = Counter(state.values())
                for treatment in ("all", "defer_conflicts"):
                    prefix = (
                        layer,
                        policy,
                        treatment,
                        freq["in"],
                        freq["out"],
                        freq["conflict"],
                        freq["free"],
                    )
                    if treatment == "all" and freq["conflict"]:
                        summary((*prefix, 0, "", "", "", "", "infeasible"))
                        continue
                    compulsory = low | {u for u in optional if state[blocks[u]] == "in"}
                    possible = low | {u for u in optional if state[blocks[u]] != "out"}
                    status = (
                        "excluded"
                        if compulsory != low
                        else "required"
                        if possible == low
                        else "optional"
                    )
                    ways = 1 << (freq["free"] + freq["conflict"])
                    summary(
                        (
                            *prefix,
                            ways,
                            len(compulsory),
                            len(possible),
                            label(compulsory),
                            label(possible),
                            status,
                        )
                    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    study = args.root / "study"
    focal, refs, blocks, choices = register(study)
    constraints = grade(study, args.out, refs, focal)
    bounds(study, args.out, blocks, choices, constraints)


if __name__ == "__main__":
    main()
