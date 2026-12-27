"""G35 profiles. Resolve each estimand on its own locus and tip denominator."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm, prod

from .grass_counts import CELLS, WORDS, margins, unpack
from .grass_delete import SENSITIVITY
from .grass_trees import COLUMNS, ORDERS, PANELS, SPLIT
from .registry import verify_files
from .systematics import ensure, rows
from .window_counts import DIRECTIONS, decimal, exact

SIGNS = DIRECTIONS[:3]
HEADINGS = (
    [("native", p) for p in PANELS]
    + [("grouped", p) for p in PANELS]
    + [(mode, s) for mode, sides in ORDERS.items() for s in sides]
)


def grouped(counts):
    """One equal-weight vote for each measured part, then one vote per identifier.

    The returned integers encode a rational frequency. They are not raw counts.
    """
    sizes = [sum(v) for v in counts]
    if not any(sizes):
        return (0, 0, 0, 0)
    den = lcm(*(n for n in sizes if n))
    return tuple(
        sum(v[j] * (den // n) for v, n in zip(counts, sizes, strict=True) if n) for j in range(4)
    )


def majority(counts):
    n = sum(counts)
    for k, v in zip(SIGNS, counts[:3], strict=True):
        if v * 2 > n:
            return k
    return "mixed" if n else "missing"


def measure_native(panel):
    lookup = defaultdict(dict)
    for row in rows(CELLS / "native.tsv.gz"):
        p, test, g = row["panel"], row["test"], row["gene"]
        values = tuple(int(row[k]) for k in DIRECTIONS)
        ensure(
            sum(values) == prod(int(row[k]) for k in COLUMNS) and min(values) >= 0, "invalid native row"
        )
        ensure(g not in lookup[p, test], "repeated native row")
        lookup[p, test][g] = values
    ensure(len(lookup) == len(panel.questions) * len(PANELS), "unexpected test")
    profiles = {}
    species = []
    split = []
    for test in panel.questions:
        for p in PANELS:
            values = lookup[p, test]
            standard = panel.shared([p])
            ensure(
                set(values)
                == set(standard) | {"species"} | {g + "_" + a for g in SPLIT for a in ("1P", "2P")},
                "changed gene coverage",
            )
            profiles["native", p, test] = {g: values[g] for g in standard}
            evidence = profiles["native", p, test].copy()
            for g in sorted(SPLIT):
                a, b = values[g + "_1P"], values[g + "_2P"]
                joint = grouped([a, b])
                evidence[g] = joint
                split.append(
                    dict(
                        side=p,
                        test=test,
                        gene=g,
                        first=sum(a),
                        second=sum(b),
                        first_vote=majority(a),
                        second_vote=majority(b),
                        direction=majority(joint),
                        **{"weight_" + k: v for k, v in zip(DIRECTIONS, joint, strict=True)},
                    )
                )
            profiles["grouped", p, test] = evidence
            species.append(
                dict(
                    test=test,
                    side=p,
                    quartets=sum(values["species"]),
                    apparent=majority(values["species"]),
                    **dict(zip(DIRECTIONS, values["species"], strict=True)),
                )
            )
    return profiles, species, split


def combined(panel, profiles):
    histograms = defaultdict(dict)
    for row in rows(CELLS / "paired.tsv.gz"):
        mode, test, g = row["mode"], row["test"], row["gene"]
        sides = ORDERS[mode]
        cells = unpack(row, len(sides))
        ensure(g not in histograms[mode, test], "duplicate joint observation")
        histograms[mode, test][g] = cells
        for p, values in zip(sides, margins(cells, len(sides)), strict=True):
            profiles.setdefault((mode, p, test), {})[g] = values
            if p in PANELS:
                larger = profiles["native", p, test][g]
                ensure(
                    all(a <= b for a, b in zip(values, larger, strict=True)),
                    "wrong visibility restriction",
                )
    for mode, sides in ORDERS.items():
        genes = panel.shared(sides)
        for test in panel.questions:
            ensure(list(histograms[mode, test]) == genes, "missing joint row")
    for test in panel.questions:
        for p in ORDERS["shared"]:
            before = "trio" if p in PANELS else "matched"
            for g, small in profiles["shared", p, test].items():
                large = profiles[before, p, test][g]
                ensure(
                    all(i <= j for i, j in zip(small, large, strict=True)), "unrelated paired panels"
                )
    return histograms


def score(ordinal, mode, side, test, entries):
    measured = [(ordinal[g], v) for g, v in entries.items() if any(v)]
    info = exact(measured)[0]
    # Do not count virtual integers used to equalize 1P/2P as observations.
    if mode == "grouped":
        for name in DIRECTIONS:
            info["count_" + name] = ""
    return dict(
        mode=mode, side=side, test=test, loci=len(entries), missing=len(entries) - len(measured), **info
    )


def compare(mode, test, histograms, profiles):
    """Project each sparse multiway table onto every pair without changing the tip set."""
    labels = ORDERS[mode]
    active = [v for v in histograms.values() if v]
    total = sum(sum(v.values()) for v in active)
    for i, j in combinations(range(len(labels)), 2):
        left, right = labels[i], labels[j]
        v1 = profiles[mode, left, test]["vote"]
        v2 = profiles[mode, right, test]["vote"]
        different = v1 in SIGNS and v2 in SIGNS and v1 != v2
        target = WORDS[SIGNS.index(v1)] + WORDS[SIGNS.index(v2)] if different else ""
        aggregate = Counter()
        means = []
        switches = []
        for hist in active:
            by_pair = Counter()
            for code, count in hist.items():
                by_pair[code[i] + code[j]] += count
            aggregate.update(by_pair)
            n = sum(by_pair.values())
            switches.append(
                Fraction(sum(v for (a, b), v in by_pair.items() if a != b and "U" not in (a, b)), n)
            )
            if target:
                means.append(Fraction(by_pair[target], n))
        stable = sum(v for (a, b), v in aggregate.items() if a == b and a != "U")
        changed = sum(v for (a, b), v in aggregate.items() if a != b and "U" not in (a, b))
        unclear = total - stable - changed
        ensure(
            unclear == sum(v for code, v in aggregate.items() if "U" in code), "unresolved partition"
        )
        yield {
            "mode": mode,
            "test": test,
            "left": left,
            "right": right,
            "left_vote": v1,
            "right_vote": v2,
            "usable": len(active),
            "quartets": total,
            "stable": stable,
            "switched": changed,
            "any_unresolved": unclear,
            "switch_mean": decimal(sum(switches) / len(switches)) if active else "",
            "opposite": int(different),
            "direct": aggregate[target] if different else "",
            "direct_mean": decimal(sum(means) / len(means)) if means else "",
            "direct_min": decimal((sum(means) - max(means)) / (len(means) - 1))
            if len(means) > 1
            else "",
            "cells": ",".join(f"{code}:{aggregate[code]}" for code in sorted(aggregate)),
        }


def profiles(panel):
    verify_files(CELLS, ("native.tsv.gz", "paired.tsv.gz", "summary.json"))
    verify_files(SENSITIVITY, ("vectors.tsv.gz", "votes.tsv.gz", "reference.json"))
    values, species, split = measure_native(panel)
    histograms = combined(panel, values)
    answers = {}
    for test in panel.questions:
        for mode, p in HEADINGS:
            key = mode, p, test
            answers[key] = score(panel.ordinals, mode, p, test, values[key])
    ensure(len(answers) == len(values), "missing profile")
    for row in rows(SENSITIVITY / "votes.tsv.gz"):
        if row["removed"] != "0":
            continue
        mode = "native" if row["scope"] == "native" else "matched"
        check = answers[mode, row["side"], row["test"]]
        ensure(all(str(v) == row[k] for k, v in check.items() if k in row), "baseline mismatch")
    comparisons = [
        r for (mode, test), hist in histograms.items() for r in compare(mode, test, hist, answers)
    ]
    return answers, species, split, comparisons
