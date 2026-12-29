"""G98. Explain G95 changes by original edge splits and exact annotation cutoffs."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from study.kew3_pair.check import parse_original

from .kew3 import META, UNKNOWN, E, S
from .marine_external import HOME as BASE
from .marine_external import MODES, OTHER
from .quartet_rows import encode, parse_published, prune
from .seagrass_reference_byqm import BYQM, K3, regions
from .systematics import dump, ensure, rows, tsv

HOME = BASE.parent / "g98"


def labels(source):
    hashes = {(int(r["release"]), r["type"]): r["sha256"] for r in rows(META / "sources.tsv")}
    with TemporaryDirectory() as folder:
        path = Path(folder) / "labels.tsv"
        parse_original(source, 3, hashes, path)
        return {r["label"]: int(r["k3_row"] or UNKNOWN) for r in rows(path)}


def edges(tree, mapping, pool):
    projected = defaultdict(list)
    pair = {BYQM, OTHER}
    isolated = False

    def visit(t, root=False):
        nonlocal isolated
        if isinstance(t, str):
            return 1, frozenset([mapping[t]]) & pool
        children, support = t
        parts = [visit(child) for child in children]
        size = sum(a for a, b in parts)
        selected = frozenset().union(*(b for a, b in parts))
        if not root:
            ensure(support is not None and 0 <= support <= 1, "edge annotation")
            # Count both orientations; rooted labels need no root-edge interpretation.
            if selected == pair and size == 2:
                isolated = True
            projected[selected, size].append(support)
        return size, selected

    n, observed = visit(tree, True)
    result = defaultdict(list)
    for (side, size), scores in projected.items():
        if n - size == 2 and observed - side == pair:
            isolated = True
        if len(side) >= 2 and len(observed - side) >= 2:
            result[side].extend(scores)
    return result, observed, isolated


def quartet(splits, l, r, e, c):
    members = {l, r, e, c}
    annotations = []
    votes = set()
    for side, values in splits.items():
        x = members & side
        if len(x) == 2:
            mate = (x if l in x else members - x) - {l}
            votes.add({r: "A", e: "B", c: "C"}[next(iter(mate))])
            annotations.extend(values)
    ensure(len(votes) <= 1, "incompatible splits")
    return next(iter(votes), "U"), len(annotations), max(annotations, default=None)


def score_table(details):
    intervals = []
    for mode in MODES:
        current = defaultdict(Counter)
        all_values = {Decimal(0), Decimal(1)}
        sizes = Counter()
        for r in details:
            i = r["position"]
            sizes[i] += 1
            if r[mode] == "C":
                x = r[mode + "_max"]
                current[i][x] += 1
                all_values.add(x)
        ensure(len(sizes) == 53, "number of loci")
        low = None
        for hi in sorted(all_values):
            freq = {
                i: Fraction(sum(n for v, n in current[i].items() if v >= hi), count)
                for i, count in sizes.items()
            }
            row = {"mode": mode, "lo_open": low, "hi_closed": hi}
            for half, j in [("all", None), ("even", 0), ("odd", 1)]:
                vals = [v for i, v in freq.items() if j is None or i % 2 == j]
                row["mean_" + half] = str(sum(vals) / len(vals))
                row["min_" + half] = str((sum(vals) - max(vals)) / (len(vals) - 1))
            row["pass_C"] = int(
                all(Fraction(row["min_" + h]) > Fraction(1, 2) for h in ("all", "even", "odd"))
            )
            intervals.append(row)
            low = hi
    return intervals


def compute(source):
    names = labels(source)
    right, side = regions()
    pool = right | side | {S, E, BYQM, OTHER}
    target = {
        r["locus"]: int(r["position"])
        for r in rows(BASE / "results/ledger.tsv")
        if r["batch"] == "full"
        and r["mode"] == "both"
        and r["position"] != "-1"
        and r["joint"] == "1"
    }
    summary = []
    records = []
    counts = Counter()
    for data in rows(K3 / "ledger.tsv"):
        locus = data["locus"]
        if locus not in target:
            continue
        pos = target[locus]
        raw = (source / data["source"]).read_bytes()
        ensure(sha256(raw).hexdigest() == data["source_sha256"], "original tree")
        tree, _, _ = parse_published(raw.decode("utf-8-sig"))
        ensure(
            sha256(encode(prune(tree, names)).encode()).hexdigest() == data["numeric_sha256"],
            "numbered tree",
        )
        splits, leaves, isolated = edges(tree, names, pool)
        R, C = right & leaves, side & leaves
        path = [
            (k if BYQM in k else leaves - k, len(v))
            for k, v in splits.items()
            if (BYQM in k) != (OTHER in k)
        ]
        rank = {i: sum(n for part, n in path if i not in part) for i in leaves - {BYQM, OTHER}}
        adjacent = any(x == {BYQM, OTHER} or leaves - x == {BYQM, OTHER} for x in splits)
        changed = []
        for r, c in product(sorted(R), sorted(C)):
            row = {"position": pos, "locus": locus, "R": r, "C": c}
            pattern = ""
            for mode, (l, e) in MODES.items():
                call, n, score = quartet(splits, l, r, e, c)
                pattern += call
                row.update({mode: call, mode + "_edges": n, mode + "_max": score})
            counts[locus, pattern] += 1
            row["change"] = int(len(set(pattern)) > 1)
            row["ceiling"] = (
                min((row[m + "_max"] for m in MODES), default=None) if row["change"] else None
            )
            if row["change"]:
                changed.append({r, c})
            records.append(row)
        shared = set.intersection(*changed) if changed else set()
        eliminate = sorted(x for x in shared if (x in R and len(R) > 1) or (x in C and len(C) > 1))
        summary.append(
            {
                "position": pos,
                "locus": locus,
                "isolated": int(isolated),
                "projected_pair": int(adjacent),
                "path_edges": sum(v for k, v in path),
                "attachments": len(set(rank.values())),
                "rank": ",".join(f"{i}:{v}" for i, v in sorted(rank.items())),
                "R": len(R),
                "C": len(C),
                "pairs": len(R) * len(C),
                "changed": len(changed),
                "removable": ",".join(map(str, eliminate)),
            }
        )
    control = {
        (r["locus"], r["pattern"]): int(r["count"])
        for r in rows(BASE / "results/patterns.tsv")
        if r["batch"] == "full" and r["position"] != "-1"
    }
    ensure(counts == control, "G95 mismatch")
    results = {
        "paths.tsv": tsv(summary),
        "quartets.tsv": tsv(records),
        "thresholds.tsv": tsv(score_table(records)),
    }
    results["manifest.json"] = dump({k: sha256(v.encode()).hexdigest() for k, v in results.items()})
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kew", required=True, type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out:
        args.out.mkdir()
    for name, data in compute(args.kew).items():
        if args.out:
            (args.out / name).write_text(data)
        else:
            ensure(data == (HOME / "results" / name).read_text(), name)
