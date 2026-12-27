"""Recheck by material sets and demonstrate what an already contracted ancestor would change."""

import argparse
import csv
import gzip
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent


def table(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def require(cond, field):
    if not cond:
        raise ValueError(field)


def inspect(study):
    U = {int(r["left"]) for r in table(study / "kew3_pair/pairs.tsv.gz")}
    scaffold = list(table(study / "g27/g23/inputs/scaffold.tsv.gz"))
    parent = {r["node"]: r["parent"] for r in scaffold}
    members = defaultdict(set)
    # Ascend every eligible G10 leaf, instead of folding bit sets down the tree.
    for r in scaffold:
        if not r["left"] or int(r["left"]) not in U:
            continue
        i = r["node"]
        while i:
            members[i].add(int(r["left"]))
            i = parent[i]
    original = list(table(study / "g31/results/N_working.tsv.gz"))
    sources = {r["id"]: r["source"] for r in original}
    contracted = {r["source"]: sources.get(r["parent"], "") for r in original}
    projections = {
        r["projection"]: {int(t) for t in r["members"].split(",") if t}
        for r in table(HERE / "projections.tsv.gz")
    }
    b_parent = {}
    published = {"1": U}
    for r in table(HERE / "nodes.tsv.gz"):
        i = r["node"]
        group = projections[r["projection"]]
        require(len(group) == int(r["visible"]), i)
        if r["tree"] == "A":
            require(i in contracted and members[i] == group, i)
        else:
            b_parent[i] = r["parent"]
            published[i] = group

    def exterior(index, edges, n, d):
        if not d:
            return "", set()
        while True:
            n = edges[n]
            found = index[n] & d
            if found:
                return n, found

    changed = []
    for r in table(HERE / "issues.tsv.gz"):
        i, j = r["node"], r["B_first"]
        A = members[i]
        B = published[j]
        X = A & B
        Z = A - B
        Y = B - A
        D = U - (A | B)
        top, DA = exterior(members, parent, i, D)
        other, DB = exterior(published, b_parent, j, D)
        C = DA & DB
        require(X and Y and Z and (top, other) == (r["A_top"], r["B_top"]), "upstream")
        for key, area in {
            "A": A,
            "B": B,
            "X": X,
            "Z": Z,
            "Y": Y,
            "D": D,
            "DA": DA,
            "DB": DB,
            "C": C,
        }.items():
            digest = sha256(
                ",".join(map(str, sorted(area))).encode("ascii")
            ).hexdigest()
            require(r[key] == digest and int(r["n" + key]) == len(area), key)
            if "min" + key in r:
                require(r["min" + key] == str(min(area, default="")), key)
        # Negative control only. Never replace a reported DA with this value.
        wrong, new = exterior(members, contracted, i, D)
        require(DA <= new, "contraction")
        if DA != new:
            changed.append(
                (
                    i,
                    r["B"],
                    top,
                    wrong,
                    len(DA),
                    len(new),
                    int(r["strict"]),
                    C != new & DB,
                )
            )
    return sorted(changed)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path("."))
    p.add_argument(
        "--changes", type=Path, help="Optional new TSV of incorrect-ancestor examples"
    )
    a = p.parse_args()
    changes = inspect(a.root / "study")
    print("G10 sets, nine digests and minima per test agree")
    print(
        "Incorrect ancestor would change DA:",
        len(changes),
        "from",
        len({r[0] for r in changes}),
        "nodes, including",
        sum(r[6] for r in changes),
        "strict comparisons. C also changes:",
        sum(r[7] for r in changes),
    )
    if a.changes:
        with a.changes.open("x", encoding="utf-8", newline="") as stream:
            w = csv.writer(stream, delimiter="\t", lineterminator="\n")
            w.writerow(
                [
                    "node",
                    "B",
                    "G10_top",
                    "wrong_top",
                    "DA_size",
                    "wrong_size",
                    "strict",
                    "would_change_C",
                ]
            )
            w.writerows(changes)


if __name__ == "__main__":
    main()
