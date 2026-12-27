"""Cross-check the fixed i10-n00065 frame using direct leaf sets and G10 IDs."""

import argparse
import csv
import gzip
import re
from collections import Counter
from pathlib import Path


def rows(path):
    with gzip.open(path, "rt", encoding="ascii", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def require(ok):
    if not ok:
        raise ValueError("inconsistent focus coverage")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="scope.py result directory")
    args = p.parse_args()
    # Includes noncontiguous members of the original G10 groups.
    a = set(range(31, 332))
    r = set(range(116, 122))
    c = set(range(332, 4281)) | {17018}
    d = set(range(1, 20476)) - a - c
    near = d - set(range(1, 31)) - {4756}
    expected = {65: a, 66: a - r, 655: r, 666: c, 8565: near}
    descendants = {k: set() for k in expected}
    paths = {}
    for row in rows(args.root / "study/g27/g23/inputs/scaffold.tsv.gz"):
        path = paths.get(row["parent"], set()) | ({int(row["node"][5:])} & expected.keys())
        paths[row["node"]] = path
        if row["left"]:
            for k in path:
                descendants[k].add(int(row["left"]))
    require(descendants == expected)
    edges = list(rows(args.root / "study/g27/g23/inputs/matching.tsv.gz"))
    table = list(rows(args.out / "focus.tsv.gz"))
    for key in sorted({r["panel"] for r in table}):
        source = "onekp" if key == "onekp-loci" else "nuclear"
        policy = "literal_runs" if key == "z24-literal" else "same_unit"
        refs = {
            int(e["left"]): int(e["right"])
            for e in edges
            if e["peer"] == source and e["policy"] == policy
        }
        panel = "z24-loci" if key == "z24-literal" else key
        L, R, C, D, N = ({refs[j] for j in x if j in refs} for x in (a - r, r, c, d, near))
        if source == "onekp":
            require({x: refs[x] for x in a if x in refs} == {88: 579, 253: 584})
        entries = [e for e in table if e["panel"] == key]
        optional = {int(e["tip"]): Counter() for e in entries}
        require(not set(optional) & set(refs.values()))
        for ordinal, entry in enumerate(rows(args.trees / panel / "topologies.tsv.gz")):
            tips = set(map(int, re.findall("[0-9]+", entry["tree"])))
            l, h, x, y, z = (len(tips & s) for s in (L, R, C, D, N))
            base = (l + h) * x * y
            inner = l * h * x
            nearout = (l + h) * x * z
            projected = int({579, 584} <= tips) * x if source == "onekp" else inner
            for tip in tips & optional.keys():
                tally = optional[tip]
                tally["seen"] += 1
                tally["direct_in"] += bool(inner)
                tally["direct_out"] += bool(base)
                tally["near_out"] += bool(nearout)
                tally["projected_in"] += bool(projected)
                tally["projected_both"] += bool(projected and base)
                tally[("common_out_even", "common_out_odd")[ordinal % 2]] += bool(nearout and base)
                tally["n_direct_in"] += inner
                tally["n_direct_out"] += base
                tally["n_near_out"] += nearout
                if source == "onekp":
                    for j in (579, 584):
                        tally[f"sole{j}"] += int(j in tips and x > 0 and y > 0)
        for e in entries:
            for field, n in optional[int(e["tip"])].items():
                if field in e:
                    require(int(e[field]) == n)
        for layer in ("working", "strict"):
            trials = [optional[int(e["tip"])] for e in entries if e["layer"] == layer]
            totals = [sum(t[f] for t in trials) for f in ("n_direct_in", "n_direct_out", "n_near_out")]
            single = (
                [min(t[f"sole{j}"] for t in trials) for j in (579, 584)] if source == "onekp" else []
            )
            print(key, layer, len(trials), *totals, *single, sep="\t")


if __name__ == "__main__":
    main()
