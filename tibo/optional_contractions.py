"""G39 post-hoc OneKP diagnostic. Kept out of the preregistered G39/G40 primary screen."""

import argparse
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .optional_counts import COUNTS
from .optional_input import AUDIT, HOME, LAYERS, Design
from .optional_scores import RESULTS, membership, solve
from .published_panels import numerical
from .quartet_rows import integers
from .systematics import dump, ensure, rows, tsv

RAW, MAIN = "onekp-uncontracted", "onekp-loci"
OUT = HOME / "onekp"


def splits(tree):
    """Bit masks of all nontrivial unrooted splits; complementary sides name the same edge."""
    below = []

    def mask(t):
        if isinstance(t, int):
            ensure(1 <= t <= 1178, "unknown OneKP leaf")
            return 1 << (t - 1)
        combined = 0
        for branch in t:
            group = mask(branch)
            ensure(not group & combined, "repeated OneKP leaf")
            combined |= group
        below.append(combined)
        return combined

    universe = mask(tree)
    return universe, {min(g, universe ^ g) for g in below if (universe ^ g).bit_count() > 1}


def topology(trees):
    for (gene, a), (key, b) in zip(numerical(trees, RAW), numerical(trees, MAIN), strict=True):
        left, before = splits(integers(a))
        right, after = splits(integers(b))
        ensure(gene == key and left == right, f"different materials in OneKP at {gene}")
        yield {
            "locus": gene,
            "leaves": left.bit_count(),
            "before": len(before),
            "after": len(after),
            "removed": len(before - after),
            "added": len(after - before),
        }


def raw_cells():
    with gzip.open(AUDIT / "cells.tsv.gz", "rt", encoding="ascii") as f:
        for line in f:
            if "\tonekp-uncontracted\tO\t" in line:
                fields = line.rstrip("\n").split("\t")
                yield (fields[3], fields[6]), tuple(map(int, fields[7:]))


def cap(resolved):
    """Upper bound on any one direction's delete-one minimum; never used as a vote."""
    ensure(len(resolved) >= 2, "unassessable bound")
    return (sum(resolved) - max(resolved)) / (len(resolved) - 1)


def changes(trees, grades):
    markers = list(topology(trees))
    info = {r["locus"]: r for r in markers}
    ensure(len(info) == len(markers) == 410, "bad OneKP marker list")
    raw = dict(raw_cells())
    measured, shifts = defaultdict(list), []
    for r in rows(COUNTS / "primary.tsv.gz"):
        if r["panel"] == MAIN and r["question"] == "O":
            unit, g = r["unit"], r["locus"]
            before = raw.pop((unit, g))
            after = tuple(int(r[k]) for k in ("x", "z", "y", "d", "xz", "xy", "yz", "u"))
            ensure(
                before[:4] == after[:4] and sum(before[4:]) == sum(after[4:]),
                "OneKP denominator changed",
            )
            n = sum(after[4:])
            if not n:
                continue
            diff = [a - b for a, b in zip(before[4:7], after[4:7], strict=True)]
            ensure(sum(diff) == after[7] - before[7], "inconsistent direction balance")
            if not info[g]["added"]:
                ensure(min(diff) >= 0, "resolution added under a pure contraction")
            measured[unit].append(Fraction(n - after[7], n))
            shifts.append(
                {
                    "unit": unit,
                    "locus": g,
                    "n": n,
                    "drop_A": diff[0],
                    "drop_B": diff[1],
                    "drop_C": diff[2],
                    "change_U": sum(diff),
                    "pure": int(not info[g]["added"]),
                }
            )
    ensure(not raw and len(measured) == 24, "missing OneKP O comparison")
    limits = []
    for unit, resolution in sorted(measured.items()):
        before, after = [grades[p, unit] for p in (RAW, MAIN)]
        bound = cap(resolution)
        ensure(len(resolution) == int(before["n"]) == int(after["n"]), "OneKP observations")
        limits.append(
            {
                "unit": unit,
                "record": after["record"],
                "tip": after["tip"],
                "loci": len(resolution),
                "before": before["vote"],
                "after": after["vote"],
                "before_U": before["mean_U"],
                "after_U": after["mean_U"],
                "max_possible": format(float(bound), ".15g"),
                "below_or_equal": int(2 * bound <= 1),
            }
        )
    return markers, shifts, limits


def replacement(design):
    # Swap the specified treatment. Never stack its votes on top of the main OneKP panel.
    grouped = defaultdict(dict)
    for r in rows(RESULTS / "profiles.tsv.gz"):
        if r["panel"] in (RAW, "z24-loci") and r["window"] == "own" and r["question"] in ("O", "I"):
            grouped[r["panel"], r["unit"], r["question"]][r["subset"]] = r["vote"]
    swapped = []
    for (p, u, q), parts in grouped.items():
        ensure(set(parts) == {"all", "even", "odd"}, "missing subset")
        v = parts["all"]
        hard = v if v in ("A", "B", "C") and len(set(parts.values())) == 1 else ""
        swapped.append(
            {
                "panel": MAIN if p == RAW else p,
                "unit": u,
                "question": q,
                "vote": v,
                "unanimous": hard,
                "window": "own",
            }
        )
    tests = membership(swapped)
    for layer in LAYERS:
        _, bounds = solve(design, layer, "split", tests)
        yield dict(scenario="posthoc_replace_onekp", **bounds[0])


def run(trees, out=None):
    grades = {
        (r["panel"], r["unit"]): r
        for r in rows(RESULTS / "profiles.tsv.gz")
        if r["question"] == "O" and r["subset"] == "all" and r["window"] == "own"
    }
    markers, shifts, limits = changes(trees, grades)
    summary = {
        "markers": len(markers),
        "pure": sum(not r["added"] for r in markers),
        "removed_splits": sum(r["removed"] for r in markers),
        "added_splits": sum(r["added"] for r in markers),
        "assessed": len(shifts),
        "positive_change_U": sum(r["change_U"] > 0 for r in shifts),
        "floor_blocked": sum(r["below_or_equal"] for r in limits),
        "states": dict(sorted(Counter(r["before"] + "/" + r["after"] for r in limits).items())),
    }
    products = {
        "splits.tsv": tsv(markers),
        "changes": shifts,
        "limits.tsv": tsv(limits),
        "sensitivity.tsv": tsv(replacement(Design())),
        "summary.json": dump(summary),
    }
    return deliver(out or OUT, products, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(run(args.trees, args.out))
