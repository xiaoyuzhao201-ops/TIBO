"""Look for exact reuse of the paired four regions and underlying counts.
This compares G23 direct questions with the G22 paired original neighbourhoods
and the existing literal-run control. It does not alter either study's decisions.
"""

import argparse
import csv
import gzip
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.resolve()))
from membership import Topology, require, rows


def loaded(path):
    return json.loads(path.read_text())


def parse(s):
    return frozenset(int(i) for i in s.split(",") if i)


def run(folder, out):
    tables = Path("study/g23")
    t = Topology(tables / "inputs/scaffold.tsv.gz")
    register = {
        r["sample"]: int(r["left"]) for r in rows(tables / "inputs/scaffold.tsv.gz") if r["sample"]
    }
    controls = {r["node"]: r for r in rows(tables / "controls.tsv")}
    cross = {r["previous"]: r for r in rows("study/g11/comparison.tsv")}
    links = defaultdict(set)
    for r in rows(tables / "inputs/matching.tsv.gz"):
        if r["peer"] == "nuclear":
            links[r["policy"]].add(int(r["left"]))
    matrix = {
        r["test"]: tuple(parse(r[k]) for k in ("x", "z", "y"))
        for r in rows(tables / "inputs/matrix.tsv.gz")
    }
    cases = [
        r
        for r in rows(tables / "results/comparisons.tsv.gz")
        if r["peer"] == "nuclear" and r["primary"] == "1"
    ]
    manifest = loaded(folder / "trials.json")
    verified = defaultdict(dict)
    identical = Counter()
    for policy in ("same_unit", "literal_runs"):
        (trial,) = [
            r
            for r in manifest["trials"]
            if r["peer"] == "nuclear" and r["profile"] == "main" and r["policy"] == policy
        ]
        filename = folder / trial["file"]
        buf = gzip.decompress(filename.read_bytes())
        order = {test: j for j, test in enumerate(trial["tests"])}
        base = Path("data/agreements/g10")
        prior = base / ("matched" if policy == "same_unit" else "runs/matched")
        manifest_old = list(rows(prior / "manifest.tsv"))
        require(trial["loci"] == [r["locus"] for r in manifest_old], "mismatched loci")
        direct = {r["node"]: r for r in rows(prior / "summary.tsv.gz") if r["direct"] == "1"}
        selected = {}
        U = links[policy]
        for c in cases:
            if c["policy"] != policy:
                continue
            k = c["node"]
            if k not in direct:
                continue
            x, z, y = matrix[c["test"]]
            d = U - x - y - z
            l, r = t.children[k]
            (s,) = set(t.children[t.parent[k]]) - {k}
            a, b, o = [U.intersection(register[u] for u in t.members[v]) for v in (l, r, s)]
            if (a == x and b == z or a == z and b == x) and o in (y, d):
                require(k not in selected, "unexpected second exact reuse")
                selected[k] = c, x == b, y != o
        print(policy, "same regions", len(selected))
        for r in rows(prior / "cells.tsv.gz"):
            k = r["node"]
            if k not in selected:
                continue
            c, swap_first, swap_second = selected.pop(k)
            j = order[c["test"]]
            n = 0
            for i, field in enumerate(r["ordered_counts"].split(";")):
                values = list(map(int, field.split(",")))
                sizes = values[:4]
                if swap_first:
                    sizes[0], sizes[1] = sizes[1], sizes[0]
                if swap_second:
                    sizes[2], sizes[3] = sizes[3], sizes[2]
                n += int(math.prod(sizes) > 0)
                for side, orig in enumerate((values[4:7] + [0], values[7:])):
                    if swap_first != swap_second:
                        orig[1], orig[2] = orig[2], orig[1]
                    new = struct.unpack_from("<4H4Q", buf, 80 * (i * len(order) + j) + side * 40)
                    require(
                        tuple(sizes + orig) == new,
                        ("different paired quartet counts", k, c["test"], i, side),
                    )
                    identical["total"] += 1
                    if math.prod(sizes):
                        identical["measured"] += 1
            require(
                i + 1 == len(trial["loci"]) and n == int(c["a_loci"]) == int(c["b_loci"]),
                "missing locus",
            )
            verified[k][policy] = c["test"]
        require(not selected, "missing original counts")
    print("verified original count records", dict(identical))
    summary = []
    for k, r in sorted(controls.items()):
        view = verified[k]
        kept = int(r["prior_genetic"]) and r["main"] == "supports"
        both = kept and r["halves"] == "supports" and cross[k]["locus_review"] == "1"
        summary.append(
            {
                "node": k,
                "id": r["id"],
                "prior_genetic": r["prior_genetic"],
                "main": r["main"],
                "halves": r["halves"],
                "cohort31": int(kept),
                "cohort16": int(both),
                "primary": r["comparisons"],
                "same_unit_repeat": view.get("same_unit", ""),
                "same_runs_repeat": view.get("literal_runs", ""),
                "remaining": int(r["comparisons"]) - len(view),
            }
        )
    with out.open("w", encoding="utf-8") as dest:
        w = csv.DictWriter(dest, list(summary[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(summary)
    for label, include in [
        ("all", lambda r: True),
        ("prior", lambda r: r["prior_genetic"] == "1"),
        ("31", lambda r: r["cohort31"]),
        ("16", lambda r: r["cohort16"]),
    ]:
        group = [r for r in summary if include(r)]
        measures = {k: sum(bool(r[k]) for r in group) for k in ("same_unit_repeat", "same_runs_repeat")}
        measures.update(
            n=len(group),
            any_repeat=sum(bool(verified[r["node"]]) for r in group),
            no_other_primary=sum(r["remaining"] == 0 for r in group),
            other_primary=sum(r["remaining"] for r in group),
        )
        print(label, json.dumps(measures, sort_keys=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trials", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    run(a.trials, a.out)
