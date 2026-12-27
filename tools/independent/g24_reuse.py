"""Compare G24 queries to whole earlier four-region experiments.

Canonicalize *only* to detect exact four-region reuse. Different assignments of
the same regions can ask different biological questions. This diagnostic does not
change the primary decisions. Run next to g24_votes.py, votes.py and g24_members.py.
"""

import argparse
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g24_votes import (
    CELL,
    F,
    R,
    U,
    bitmask,
    check,
    group,
    index,
    records,
    registration,
    scopes,
    tab,
    transcript,
)


def matrix(folder, allset, old):
    details = index(records(folder, "comparisons"), "test")
    for m in records(folder, "matrix"):
        t = m["test"]
        r = details[t]
        k = group(r)
        if old and (r["kind"] != "all" or k not in (U, R)):
            continue
        check(not m["exclude"], "unexpected excluded leaf")
        x, z, y = (bitmask(map(int, m[label].split(","))) for label in "xzy")
        parts = x, z, y, allset[k] ^ (x | z | y)
        check(
            all(parts) and sum(p.bit_count() for p in parts) == allset[k].bit_count(),
            "partition",
        )
        yield t, k, parts, r


def join(root):
    s = root / "study"
    old = s / "g23/inputs"
    new = s / "g24/inputs"
    reg = registration(old, new)
    mask = {k: bitmask(reg[k]) for k in (F, U, R)}
    g, *_ = scopes.inputs(root)
    tests = {}
    targets = defaultdict(list)
    previous = defaultdict(list)
    for t, k, v, r in matrix(new, mask, False):
        tests[t] = (k, v, r)
        targets[k, tuple(sorted(v))].append(t)
    print("G24 same quartet regions", Counter(len(v) for v in targets.values()))
    for t, k, v, r in matrix(old, mask, True):
        for current in targets.get((k, tuple(sorted(v))), ()):
            previous[current].append(t)
    print("G23 unordered matches", len(previous), sum(map(len, previous.values())))
    for t, (_, _, r) in tests.items():
        check(
            set(previous.get(t, [])) == set(filter(None, r["prior"].split(","))),
            ("regional relabelling G23", t),
        )
    paired = defaultdict(list)
    for k in (U, R, F):
        overlap = mask[k]
        for n in g.internals:
            if n == g.root:
                continue
            a, b, c = (
                bitmask(g.members[u]) & overlap for u in (*g.children[n], g.sister(n))
            )
            regions = (a, b, c, overlap ^ (a | b | c))
            if not all(regions):
                continue
            for t in targets.get((k, tuple(sorted(regions))), ()):
                paired[t].append((n, tuple(regions.index(p) for p in tests[t][1])))

    twins = {}
    for (k, _), ids in targets.items():
        if len(ids) == 1:
            continue
        check(k != F and len(ids) == 2, "unexpected multiple labelings")
        t, u = sorted(ids)
        for a, b in ((t, u), (u, t)):
            old = tests[a][1]
            order = tuple(old.index(x) for x in tests[b][1])
            check(
                permutation(order) == (0, 1, 2, 3),
                "equivalent partitions change direction",
            )
            twins[a] = b, order
    return tests, paired, twins


def permutation(order):
    # AB|CD, AC|BD and BC|AD have xor codes 1, 2 and 3 when
    # regions A, B, C, D are encoded as 0, 1, 2, 3 respectively.
    x, z, y, _ = order
    return ((x ^ z) - 1, (x ^ y) - 1, (y ^ z) - 1, 3)


def compare_cells(folder, base22, tests, paired, twins):
    trials = json.loads((folder / "trials.json").read_text())["trials"]
    counts = Counter()
    for k in (U, R):
        wanted = defaultdict(list)
        for t, items in paired.items():
            if tests[t][0] != k:
                continue
            for n, order in items:
                wanted[n].append((t, order))
        for trial in trials:
            if group(trial) != k:
                continue
            loci = trial["loci"]
            buf, width = transcript(folder, trial, loci)
            offsets = {t: 80 * j for j, t in enumerate(trial["tests"])}
            for t, (u, order) in twins.items():
                if t >= u or tests[t][0] != k:
                    continue
                for i in range(len(loci)):
                    for side in (0, 1):
                        shift = i * width + 40 * side
                        a = CELL.unpack_from(buf, offsets[t] + shift)
                        b = CELL.unpack_from(buf, offsets[u] + shift)
                        check(
                            tuple(a[j] for j in order) + a[4:] == b,
                            ("G24 relabelled cell", t, u, i, side),
                        )
                        counts["relabeled_cells"] += 1
                        counts["relabeled_usable"] += int(math.prod(b[:4]) > 0)
        if not base22:
            continue
        dest = base22 / ("matched" if k == U else "runs/matched")
        loci = [r["locus"] for r in tab(dest / "manifest.tsv")]
        (trial,) = [q for q in trials if group(q) == k and q["profile"] == "main"]
        buf, width = transcript(folder, trial, loci)
        offsets = {t: 80 * j for j, t in enumerate(trial["tests"])}
        print(
            "original projected neighbourhood",
            k[1],
            sum(map(len, wanted.values())),
            len(wanted),
        )
        for r in records(dest, "cells"):
            n = r["node"]
            if n not in wanted:
                continue
            packed = r["ordered_counts"].split(";")
            check(len(packed) == len(loci), "locus count")
            for t, order in wanted.pop(n):
                where = permutation(order)
                for i, line in enumerate(packed):
                    numbers = tuple(map(int, line.split(",")))
                    sizes = tuple(numbers[j] for j in order)
                    for side, votes in enumerate((numbers[4:7] + (0,), numbers[7:])):
                        expected = sizes + tuple(votes[j] for j in where)
                        actual = CELL.unpack_from(
                            buf, offsets[t] + width * i + 40 * side
                        )
                        check(
                            expected == actual, ("mismatched G22 cells", t, n, i, side)
                        )
                        counts["cells"] += 1
                        counts["usable"] += int(math.prod(sizes) > 0)
        check(not wanted, "missing earlier cells")
    print("Verified transcript cells", dict(counts))
    return counts


def review(root, tests, paired, twins):
    folder = root / "study/g24/results"
    decisions = index(records(folder, "decisions"), "node")
    evidence = index(records(folder, "evidence"), "test", "profile", "side")
    rows = []
    strict = []
    by_node = defaultdict(list)
    for r in records(folder, "checks"):
        n = r["node"]
        d = decisions[n]
        t = r["full"]
        row = {
            "node": n,
            "branch": r["branch"],
            "working": d["working"],
            "strict": d["strict"],
            "verdict": r["main"],
            "full": t,
            "g10_on_f": ",".join(k for k, _ in paired.get(t, ())),
        }
        for label in ("unit", "runs"):
            t = r[label]
            row[label] = t
            row[label + "_g22"] = ",".join(k for k, _ in paired.get(t, ()))
            row[label + "_g23"] = tests[t][2]["prior"] if t else ""
            row[label + "_relabel"] = twins[t][0] if t in twins else ""
        rows.append(row)
        by_node[n].append(row)

    def profile(cases):
        selected = {r[k] for r in cases for k in ("unit", "runs") if r[k]}
        canonical = {min(t, twins.get(t, (t,))[0]) for t in selected}
        same22 = {t for t in selected if paired.get(t)}
        same23 = {t for t in selected if tests[t][2]["prior"]}
        remainder = selected - (same22 | same23)
        remaining_regions = {min(t, twins.get(t, (t,))[0]) for t in remainder}
        return {
            "pairs": len(cases),
            "g10_on_f": sum(bool(r["g10_on_f"]) for r in cases),
            "queries": len(selected),
            "regions": len(canonical),
            "g22": len(same22),
            "g23": len(same23),
            "both": len(same22 & same23),
            "neither": len(remainder),
            "neither_regions": len(remaining_regions),
        }

    layers = {
        k: profile([r for r in rows if k == "all" or r[k] == "1"])
        for k in ("all", "working", "strict")
    }
    for n, cases in sorted(by_node.items()):
        d = decisions[n]
        if d["strict"] == "1":
            strict.append(
                {
                    "node": n,
                    "id": d["id"],
                    **profile(cases),
                    "halves": d["halves"],
                    "g11": d["g11"],
                    "g11_pass": d["g11_pass"],
                }
            )
    alias = {t for t in twins if t < twins[t][0]}

    def cell_counts(selected, profiles):
        v = [
            evidence[t, m, s]
            for t in selected
            for m in profiles
            for s in ("left", "right")
        ]
        return sum(int(r["loci"]) for r in v), sum(int(r["usable"]) for r in v)

    t22 = {t for t in paired if tests[t][0] != F}
    n, u = cell_counts(t22, ["main"])
    q, r = cell_counts(alias, ["main", "raw_mask", "raw"])
    for t, (v, _) in twins.items():
        for m in ("main", "raw_mask", "raw"):
            for side in ("left", "right"):
                a = evidence[t, m, side]
                b = evidence[v, m, side]
                check(
                    all(a[key] == b[key] for key in a if key != "test"),
                    ("different aggregate", t, v),
                )
    summary = {
        "layers": layers,
        "g22_main_cells": n,
        "g22_main_usable": u,
        "relabeled_cells": q,
        "relabeled_usable": r,
        "g23_links": sum(
            len(r["prior"].split(",")) for _, _, r in tests.values() if r["prior"]
        ),
        "strict_no_other_query": [r["node"] for r in strict if not r["neither"]],
        "strict_g11_and_halves": [
            r["node"] for r in strict if r["halves"] == r["g11_pass"] == "1"
        ],
    }
    files = {
        "g24_reuse.tsv": scopes.tsv(rows),
        "g24_strict_reuse.tsv": scopes.tsv(strict),
        "g24_reuse.json": (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode(
            "ascii"
        ),
    }
    return files, summary


def main(a):
    check(not a.g22 or a.trials, "--g22 requires --trials")
    tests, paired, twins = join(a.root)
    files, summary = review(a.root, tests, paired, twins)
    if a.trials:
        counts = compare_cells(a.trials, a.g22, tests, paired, twins)
        for k in ("relabeled_usable", "relabeled_cells"):
            check(counts[k] == summary[k], k)
        if a.g22:
            check(
                counts["cells"] == summary["g22_main_cells"]
                and counts["usable"] == summary["g22_main_usable"],
                "G22 cell totals",
            )
    if a.out:
        a.out.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        if a.out:
            with (a.out / name).open("xb") as f:
                f.write(data)
        else:
            check((a.verify / name).read_bytes() == data, ("file mismatch", name))
    print(files["g24_reuse.json"].decode(), end="")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument(
        "--trials",
        type=Path,
        help="Optional G24 transcript folder for relabelled cell checks",
    )
    p.add_argument(
        "--g22",
        type=Path,
        help="Optional earlier data/agreements/g10 folder for original cell checks",
    )
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    main(p.parse_args())
