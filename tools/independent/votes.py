"""Verify votes from quartet transcripts by integer bounds and exact fallback.

Run from the project root. No project code is imported.
"""

import argparse
import csv
import gzip
import json
import math
import struct
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path


def check(condition, info):
    if not condition:
        raise ValueError(info)


def tab(p):
    with gzip.open(p, "rt", encoding="utf-8") if p.suffix == ".gz" else p.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def state(v):
    if any(k in ("xy", "yz") for k in v):
        return "counter"
    if tuple(v) == ("xz", "xz"):
        return "supports"
    if any(k in ("missing", "single") for k in v):
        return "insufficient"
    return "unresolved"


def verdict(c):
    if not c:
        return "missing"
    if len(c) == 1:
        return "single"
    for j, code in enumerate(("xz", "xy", "yz")):
        # Each floor differs from the exact scaled value by less than one.
        # Deleting a largest term minimizes the mean on the reduced set.
        seq = [(r[j + 1] << 48) // r[0] for r in c]
        margin = sum(seq) - max(seq) - ((len(seq) - 1) << 47)
        if margin > 0:
            return code
        if margin > -(len(seq) - 1):
            exact = [Fraction(r[j + 1], r[0]) for r in c]
            if 2 * (sum(exact) - max(exact)) > len(seq) - 1:
                return code
    return "mixed"


def check_side(rows, saved):
    parts = [[], []]
    for idx, row in enumerate(rows):
        n = math.prod(row[:4])
        check(n == sum(row[4:]), "opportunity mismatch")
        if n:
            parts[idx % 2].append((n, *row[4:]))
    both = parts[0] + parts[1]
    result = []
    for c, k, v in zip((both, *parts), ("usable", "n0", "n1"), ("vote", "half0", "half1")):
        res = verdict(c)
        check(
            int(saved[k]) == len(c) and saved[v] == res, ("majority", saved["test"], k, res, saved[v])
        )
        result.append(res)
    for j, col in enumerate(("xz", "xy", "yz", "unresolved")):
        check(sum(r[j + 1] for r in both) == int(saved["count_" + col]), "count")
        values = [r[j + 1] / r[0] for r in both]
        if not values:
            check(not saved[col], "unexpected measurement")
        else:
            check(abs(math.fsum(values) / len(values) - float(saved[col])) < 1e-14, "mean")
        if col == "unresolved":
            continue
        if len(values) < 2:
            check(not saved["min_" + col], "unexpected minimum")
        else:
            values.remove(max(values))
            check(abs(math.fsum(values) / len(values) - float(saved["min_" + col])) < 1e-14, "min")
    return tuple(result)


def checked_votes(study, trials):
    saved = {(r["test"], r["profile"], r["side"]): r for r in tab(study / "results/evidence.tsv.gz")}
    slots = {}
    cell = struct.Struct("<4H4Q")
    counts = Counter()
    for t in json.loads((trials / "trials.json").read_text())["trials"]:
        sides = ("left", "right") if t["side"] == "pair" else (t["side"],)
        buf = gzip.decompress((trials / t["file"]).read_bytes())
        n = len(t["loci"])
        width = 40 * len(sides) * len(t["tests"])
        check(len(buf) == width * n, "byte count")
        for pos, uid in enumerate(t["tests"]):
            for offset, side in enumerate(sides):
                b = 40 * (len(sides) * pos + offset)
                obs = [cell.unpack_from(buf, b + idx * width) for idx in range(n)]
                k = uid, t["profile"], side
                r = saved.pop(k)
                check(int(r["loci"]) == n, "locus total")
                slots[k] = check_side(obs, r)
                counts["votes"] += 1
                counts["cells"] += n
                counts["usable"] += int(r["usable"])
        del buf
    check(not saved, "unused votes")
    print(json.dumps(counts))
    return slots


def global_decisions(study, slots):
    stats = Counter()
    totals = Counter()
    groups = defaultdict(list)
    comparisons = {}
    for r in tab(study / "results/comparisons.tsv.gz"):
        k = r["test"], r["profile"]
        v = [slots.pop((*k, s)) for s in ("left", "right")]
        check((r["a"], r["b"]) == (v[0][0], v[1][0]), "lost direction")
        out = tuple(state(t) for t in zip(*v, strict=True))
        check(tuple(r[j] for j in ("verdict", "first", "second")) == out, "joint direction")
        check(k not in comparisons, "duplicate result")
        comparisons[k] = out
        designated = r["profile"] == "main" and r["kind"] == "all" and r["policy"] != "overlap"
        check(designated == bool(int(r["primary"])), "scope")
        if designated:
            groups[r["node"]].append((r, out))
            stats[out[0]] += 1
    check(not slots, "unused cells")
    print(json.dumps(stats, sort_keys=True))
    controls = {r["node"]: r for r in tab(study / "controls.tsv")}
    source = {r["node"]: r for r in tab(study / "inputs/candidates.tsv.gz")}
    family = {
        "nuclear": ("z24", "z24retained", "z24cut", "z24raw", "paired_kew4", "paired_nuclear"),
        "onekp": ("onekp", "onekpraw"),
        "chen": ("chen", "chen50"),
    }

    def combine(items):
        return (
            "counter"
            if "counter" in items
            else "supports"
            if items and set(items) == {"supports"}
            else "open"
        )

    for d in tab(study / "results/decisions.tsv.gz"):
        node = d["node"]
        r = source.pop(node)
        tested = groups.pop(node, [])
        opposition = any(r[c] in ("ac", "bc") for columns in family.values() for c in columns)
        paired = any(all(r[c] == "ab" for c in columns) for columns in family.values())
        conflict = any(r["tree_" + k] == "conflict" for k in family)
        counts = Counter(t[0] for _, t in tested)
        local = r["gate"] == "candidate"
        working = local and not opposition and not counts["counter"]
        replicate = working and paired
        strict = replicate and (not conflict or (tested and counts["supports"] == len(tested)))
        check((local and conflict) == bool(tested), "unpaired challenge")
        for flag, actual in zip(("working", "replicated", "challenged"), (working, replicate, strict)):
            check(bool(actual) == bool(int(d[flag])), (flag, node))
            totals[flag] += bool(actual)
        if tested:
            control = controls.pop(node)
            condition = {
                "main": combine([out[0] for _, out in tested]),
                "halves": combine([v for _, out in tested for v in out[1:]]),
            }
            for profile in ("raw", "raw_mask"):
                condition[profile] = combine(
                    [
                        comparisons[c["test"], profile if c["peer"] == "nuclear" else "main"][0]
                        for c, _ in tested
                    ]
                )
            check(all(control[k] == v for k, v in condition.items()), "control")
            check(
                (local and paired and not opposition) == bool(int(control["prior_genetic"])),
                "prior support",
            )
            if paired and not opposition:
                totals["prior_genetic"] += 1
                totals[condition["main"]] += 1
                if strict and condition["halves"] == "supports":
                    totals["both_halves"] += 1
                if any(c["a"] == c["b"] == "xy" for c, _ in tested):
                    totals["both_xy"] += 1
    check(not groups and not controls and not source, "missed candidate")
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=Path, required=True)
    parser.add_argument("--study", type=Path, default=Path("study/g23"))
    args = parser.parse_args()
    global_decisions(args.study, checked_votes(args.study, args.trials))
