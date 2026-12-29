"""Enumerate the four recorded I cases in which unresolved quartets switch to B."""

import argparse
import json
import re
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from study.g40.constraints.history import check, items, read
from study.g40.constraints.storage import Tables, destination, digest

from .trigger import AFTER, BEFORE, HERE


def paths(text):
    """Unit edges only. A leaf stores its ancestors ordered from the root."""
    chain = []
    tips = {}
    serial = 0
    check(
        re.fullmatch(r"[0-9(),]+;", text) and not re.search(r"\)\d", text),
        "unexpected internal label",
    )
    for word in re.findall(r"\d+|[()]", text):
        if word == "(":
            serial += 1
            chain.append(serial)
        elif word == ")":
            chain.pop()
        else:
            tip = int(word)
            check(tip not in tips and chain, "duplicate or naked tip")
            tips[tip] = tuple(chain)
    check(not chain, "unclosed path")
    return tips


def direction(tree, quad):
    def distance(i, j):
        a, b = tree[quad[i]], tree[quad[j]]
        common = 0
        for x, y in zip(a, b):
            if x != y:
                break
            common += 1
        return len(a) + len(b) + 2 - 2 * common

    totals = [
        distance(0, k) + distance(*[j for j in (1, 2, 3) if j != k]) for k in (1, 2, 3)
    ]
    ordered = sorted(totals)
    check(ordered[1] == ordered[2], "four-point criterion")
    return (
        "U" if ordered[0] == ordered[1] else "ABC"[totals.index(ordered[0])],
        *totals,
    )


def run(study, trees, output):
    destination(output)
    files = Tables(HERE / "witnesses", output)
    direct = {
        r["profile"]: r
        for r in read(study / "g41/constraints/triggers/profiles.tsv")
        if r["role"] == "trigger" and r["new_fired"] == "1"
    }
    cells = [
        r
        for r in read(study / "g41/constraints/triggers/counts.tsv.gz")
        if r["profile"] in direct and r["old_B"] != r["new_B"]
    ]
    genes = {r["locus"] for r in cells}
    panels = {}
    for line in (study / "topologies/sources.jsonl").read_text().splitlines():
        meta = json.loads(line)
        name = meta["panel"]
        if name in (BEFORE, AFTER):
            file = trees / name / "topologies.tsv.gz"
            check(digest(file) == meta["numeric_sha256"], ("tree file", name))
            panels[name] = {
                r["locus"]: paths(r["tree"]) for r in read(file) if r["locus"] in genes
            }
    z24 = {
        r["record"]: int(r["tip"])
        for r in read(study / "voucher2/incidence.tsv.gz")
        if r["study"] == "nuclear"
    }
    rec = {v: k for k, v in z24.items()}
    anchor_tip = {}
    for row in read(study / "g28/results/units.tsv.gz"):
        if row["anchor"]:
            found = set(items(row["records"])) & z24.keys()
            if found:
                (raw,) = found
                anchor_tip[row["anchor"]] = z24[raw]
    children = defaultdict(list)
    parent = {}
    projection = defaultdict(set)
    for r in read(study / "g27/g23/inputs/scaffold.tsv.gz"):
        k = r["node"]
        parent[k] = r["parent"]
        children[parent[k]].append(k)
        if r["id"] in anchor_tip:
            projection[k].add(anchor_tip[r["id"]])
    for k in reversed(parent):
        projection[parent[k]].update(projection[k])
    rows = []
    for cell in cells:
        f = cell["profile"]
        context = direct[f]
        check(context["action"] == "in", "expected I question")
        node = context["node"]
        locus = cell["locus"]
        left, right = children[node]
        (outside,) = set(children[parent[node]]) - {node}
        e = z24[context["record"]]
        check(e == int(context["tip"]), "extra tip")
        a, b = (panels[name][locus] for name in (BEFORE, AFTER))
        check(a.keys() == b.keys(), ("leaf mismatch", locus))
        sides = [
            sorted(x & a.keys())
            for x in (projection[left], projection[right], {e}, projection[outside])
        ]
        check(
            [len(x) for x in sides] == [int(cell[k]) for k in ("x", "z", "y", "d")],
            "side projection",
        )
        counts = Counter()
        for q in product(*sides):
            old = direction(a, q)
            new = direction(b, q)
            check(old[0] == "U" or old[0] == new[0], ("resolved change", q))
            counts["old_" + old[0]] += 1
            counts["new_" + new[0]] += 1
            rows.append((f, node, locus, *q, *(rec[i] for i in q), *old, *new))
        check(
            all(
                counts[s + d] == int(cell[s + d])
                for s in ("old_", "new_")
                for d in "ABCU"
            ),
            ("cell mismatch", node, locus),
        )
    files.table(
        "quartets.tsv",
        "profile node locus left right extra outside left_raw right_raw extra_raw outside_raw old old_A old_B old_C new new_A new_B new_C",
        rows,
    )
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--trees", type=Path, required=True)
    args = p.parse_args()
    run(args.study, args.trees, args.out)
