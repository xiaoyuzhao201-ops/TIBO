"""A separate check for the one recovered edge, by components of the three-tip median."""

import argparse
import re
import sys
import zipfile
from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from audit import writer
from replay import (
    FILES,
    NZ,
    PAIR,
    POLICIES,
    ZIPID,
    Context,
    N,
    check,
    digest,
    table,
    trees,
)

FOCUS = "i10-n40169"
ABC = (4365, 4369, 4363)
ZABC = (9467, 9468, 9466)
NAMES = ("a", "b", "c", "d", "ab", "ac", "bc", "u")


def median(tree, selected, tips):
    sizes = [int(i in selected) for i in tips]
    d = len(selected) - sum(sizes)
    if not all(sizes) or not d:
        return (*sizes, d, 0, 0, 0, 0)
    # Consume the tree forward. At each tip retain the root-to-tip path
    # for A, B, C. At each closing bracket add the selected descendants
    # to the next active internal vertex.
    stack = []
    population = []
    paths = {}
    for word in re.findall(rb"\d+|[()]", tree):
        if word == b"(":
            stack.append(len(population))
            population.append(0)
        elif word == b")":
            j = stack.pop()
            if stack:
                population[stack[-1]] += population[j]
        else:
            i = int(word)
            population[stack[-1]] += i in selected
            if i in tips:
                paths[i] = stack.copy()
    check(
        not stack and population[0] == len(selected) and len(paths) == 3,
        "median parser",
    )
    # The unique median of three leaves is the deepest node on at least
    # two of the three paths. Integers are assigned parent before child.
    freq = Counter(j for path in paths.values() for j in path)
    center = max(j for j, n in freq.items() if n >= 2)

    def side(i):
        path = paths[i]
        if center not in path:
            return len(selected) - population[center] - 1
        child = path.index(center) + 1
        return 0 if child == len(path) else population[path[child]] - 1

    bc, ac, ab = map(side, tips)
    u = d - ab - ac - bc
    check(min(ab, ac, bc, u) >= 0, "median component")
    return (1, 1, 1, d, ab, ac, bc, u)


def run(archive, out, folder):
    check(digest(archive) == ZIPID, "archive digest")
    ctx = Context()
    for p in POLICIES:
        a = ctx.scope[p, "expanded"][FOCUS]
        b = ctx.scope[p, "scoped"][FOCUS]
        m = ctx.maps[p, "scoped"]
        check(
            a.state == "missing_b"
            and b.state == "direct"
            and b[:3] == tuple((i,) for i in ABC),
            "focus arms",
        )
        check(tuple(m[i] for i in ABC) == ZABC, "focus pairing")
    saved = {
        (r["policy"], r["panel"], r["locus"]): r
        for r in table(folder / "change_cells.tsv.gz")
        if r["node"] == FOCUS
    }
    changed = {
        (r["policy"], r["panel"]): r
        for r in table(folder / "changes.tsv")
        if r["node"] == FOCUS
    }
    proof = {k: [] for k in changed}

    def record(p, col, locus, tree, selected, tips):
        r = saved.pop((p, col, locus))
        fresh = median(tree, selected, tips)
        small = (fresh[0], 0, *fresh[2:4], 0, 0, 0, 0)
        check(
            fresh == tuple(int(r["with_" + k]) for k in NAMES)
            and small == tuple(int(r["without_" + k]) for k in NAMES),
            "focal cells",
        )
        check(fresh[1] == int(r["added_visible"]), "added membership")
        proof[p, col].append(fresh)

    with zipfile.ZipFile(archive) as z:
        for col, folder_name in FILES.items():
            print("median", col, flush=True)
            for locus, tree, x in trees(z, folder_name):
                keep = set(ctx.maps["same_unit", "scoped"].values()) | set(
                    range(NZ + 1, NZ + 13)
                )
                record("same_unit", col, locus, tree, x & keep, ZABC)
        for (locus, t, x), (gene, u, y) in zip(
            trees(z, "loci"), trees(z, FILES["z24"]), strict=True
        ):
            check(locus == gene, "paired gene")
            for p in POLICIES:
                links = ctx.maps[p, "scoped"]
                keep = {k for k, j in links.items() if k in x and j in y}
                record(p, PAIR[0], locus, t, keep, ABC)
                record(p, PAIR[1], locus, u, {links[i] for i in keep}, ZABC)
    check(not saved and len(proof) == 8, "focus coverage")
    fields = [
        "policy",
        "panel",
        "node",
        "id",
        "parent",
        "kew_a",
        "kew_b",
        "kew_c",
        "nuclear_a",
        "nuclear_b",
        "nuclear_c",
        "old_scope",
        "new_scope",
        "added_visible",
        "usable",
        "missing_pattern",
        "q_ab",
        "q_ac",
        "q_bc",
        "q_u",
        "min_ab",
        "min_ac",
        "min_bc",
        "direction",
    ]
    with writer(out, fields) as emit:
        for (p, col), rows in proof.items():
            check(len(rows) == N, "number of loci")
            good = [r for r in rows if prod(r[:4])]
            pattern = Counter(
                "".join(k for k, n in zip("abcd", r[:4]) if n == 0)
                for r in rows
                if not prod(r[:4])
            )
            means = []
            mins = []
            votes = []
            for idx, code in enumerate(NAMES[4:], 4):
                seq = [Fraction(r[idx], prod(r[:4])) for r in good]
                total = sum(seq)
                means.append(format(float(total / len(seq)), ".15g"))
                if code != "u":
                    lower = (total - max(seq)) / (len(seq) - 1)
                    mins.append(format(float(lower), ".15g"))
                    if 2 * lower > 1:
                        votes.append(code)
            result = changed[p, col]
            check(
                len(votes) == 1
                and votes[0] == result["new_state"]
                and int(result["new_usable"]) == len(good),
                "focus vote",
            )
            check(
                all(
                    abs(float(x) - float(result["new_min_" + c])) < 1e-14
                    for x, c in zip(mins, ("ab", "ac", "bc"))
                ),
                "focus mean",
            )
            emit(
                [
                    p,
                    col,
                    FOCUS,
                    ctx.order[FOCUS]["id"],
                    ctx.parent[FOCUS],
                    *ABC,
                    *ZABC,
                    "missing_b",
                    "direct",
                    sum(r[1] for r in rows),
                    len(good),
                    ",".join(f"{k}={n}" for k, n in sorted(pattern.items())),
                    *means,
                    *mins,
                    votes[0],
                ]
            )
    print("Verified focal observations", sum(map(len, proof.values())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    run(args.archive, args.folder / "focus.tsv", args.folder)
