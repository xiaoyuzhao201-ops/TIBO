"""G75. Measurement loss and within-marker changes on fixed G72 comparisons."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

from .benchmark import deliver
from .boundary_input import STUDY
from .clade_paths import HOME as PREVIOUS
from .early_decisions import source
from .systematics import dump, ensure, rows, tsv

VERSION = "g20261229.75"
RESULTS = STUDY / "g75/results"
DATA = PREVIOUS / "independent/materials"
KEYS = ["panel", "node", "unit", "question", "withdrawn"]
SCORE = ("a", "b", "c", "unresolved")


def key(r):
    return tuple(r[x] for x in KEYS)


def change_minimum(start, other, scale, restore):
    """Minimise switches under 2*(sum - max) > (n-1)*scale. Return witness positions."""
    n = len(start)
    ensure(
        n >= 2
        and len(other) == n
        and scale > 0
        and all(0 <= v <= scale for v in (*start, *other)),
        "invalid fixed-point shares",
    )
    limit = (n - 1) * scale
    total = sum(start)
    worst = max(start)
    if (2 * (total - worst) > limit) == restore:
        return ()
    trials = []
    if restore:
        # Cap the final maximum. More votes can only help at this fixed cap.
        order = sorted(
            (a - b, i)
            for i, (a, b) in enumerate(zip(start, other, strict=True))
            if a < b
        )
        for ceiling in sorted({worst} | {m for m in other if m > worst}):
            score = total - ceiling
            picks = []
            for cost, i in order:
                if other[i] > ceiling:
                    continue
                score -= cost
                picks.append(i)
                if 2 * score > limit:
                    trials.append(tuple(sorted(picks)))
                    break
    else:
        # Failure means at least one omitted index gives a non-strict majority.
        order = sorted(
            (b - a, i)
            for i, (a, b) in enumerate(zip(start, other, strict=True))
            if b < a
        )
        for omit in range(n):
            score = total - start[omit]
            picks = []
            for delta, i in order:
                if i == omit:
                    continue
                score += delta
                picks.append(i)
                if 2 * score <= limit:
                    trials.append(tuple(sorted(picks)))
                    break
    return min(trials, key=lambda t: (len(t), t)) if trials else None


def minimum(x, y, restore):
    scale = lcm(*(z.denominator for z in (*x, *y)))
    a, b = (
        [v.numerator * (scale // v.denominator) for v in values] for values in (x, y)
    )
    return change_minimum(a, b, scale, restore)


def worst(active):
    ensure(len(active) >= 2, "requires two measured markers")
    m = max(active, key=active.get)
    return m, (sum(active.values()) - active[m]) / (len(active) - 1)


def grade(values):
    ensure(len(values) >= 2, "uncallable shared half")
    winners = ""
    for i, k in enumerate("ABC"):
        _, value = worst({j: v[i] for j, v in values.items()})
        if 2 * value > 1:
            winners += k
    ensure(len(winners) < 2, "two strict majorities")
    return winners or "mixed"


def subset(which, values):
    return {i: v for i, v in values.items() if which == "all" or i % 2 == int(which)}


def direction(values, j):
    return {i: v[j] for i, v in values.items()}


def measured(items):
    before = {}
    after = {}
    loci = {}
    for i, r in enumerate(items):
        ensure(i == int(r["position"]), "marker order")
        loci[i] = r["locus"]
        counts = tuple(int(r[k]) for k in SCORE)
        new = tuple(int(r["after_" + k]) for k in SCORE)
        ensure(
            all(0 <= b <= a for a, b in zip(counts, new, strict=True)),
            "new quartet after removal",
        )
        for m, v in ((before, counts), (after, new)):
            if sum(v):
                m[i] = tuple(Fraction(k, sum(v)) for k in v)
    ensure(
        len(set(loci.values())) == len(loci) and after.keys() <= before.keys(),
        "marker identity",
    )
    return before, {i: before[i] for i in after}, after, loci


def closes(grades):
    return int(grades[0] in ("B", "C") and len(set(grades)) == 1)


def show(f):
    return str(f.numerator) + "/" + str(f.denominator)


def vectors(code, attempt, direction_id, x, y, convert, loci, tables):
    restore = attempt == "restore"
    moved = x.copy()
    if convert is None:
        extremum = max if restore else min
        best = {i: extremum(y[i], a) for i, a in x.items()}
        ensure(
            (2 * worst(best)[1] > 1) != restore,
            "missing feasible witness",
        )
        return {"count": "", "markers": "", "omit": "", "value": ""}
    for i in convert:
        ensure((x[i] < y[i]) == restore and x[i] != y[i], "wrong direction")
        moved[i] = y[i]
    omit, val = worst(moved)
    ensure((2 * val > 1) == restore, "invalid switching witness")
    for i in convert:
        tables["switches.tsv"].append(
            {
                "case": code,
                "operation": attempt,
                "position": i,
                "locus": loci[i],
                "half": i % 2,
                "direction": direction_id,
                "before": show(x[i]),
                "after": show(y[i]),
            }
        )
    return {
        "count": len(convert),
        "markers": ",".join(loci[i] for i in convert),
        "omit": loci[omit],
        "value": show(val),
    }


def analyze(case, k, items, prior, post, links, output):
    first, common, last, loci = measured(items)
    target = prior["vote"]
    j = "ABC".index(target)
    ensure(
        target in "BC" and prior["half0"] == prior["half1"] == target,
        "not an original witness",
    )
    calls = {}
    for scope, population in (("original", first), ("paired", common), ("after", last)):
        labels = []
        for col, half in enumerate(("all", "0", "1")):
            part = subset(half, population)
            omitted, value = worst(direction(part, j))
            vote = grade(part)
            labels.append(vote)
            reference = {"original": prior, "after": post}.get(scope)
            if reference:
                ensure(
                    vote == reference[("vote", "half0", "half1")[col]]
                    and len(part) == int(reference[("n", "n0", "n1")[col]]),
                    "source decision changed",
                )
            output["grades.tsv"].append(
                {
                    "case": case,
                    "scope": scope,
                    "half": half,
                    "n": len(part),
                    "vote": vote,
                    "direction": target,
                    "worst_omission": loci[omitted],
                    "floor": show(value),
                    "floor_approx": f"{float(value):.9f}",
                    "passes": int(2 * value > 1),
                }
            )
        calls[scope] = labels
        ensure(
            (labels[1:] == [target, target]) == (labels == [target] * 3),
            "whole does not follow both halves",
        )
    ensure(
        closes(calls["original"]) and not closes(calls["after"]),
        "case was not a lost vote",
    )
    fixed = direction(common, j)
    final = direction(last, j)
    summary = {
        "case": case,
        **dict(zip(KEYS, k, strict=True)),
        "record": links[0]["record"],
        "direction": target,
        "n": len(first),
        "paired": len(fixed),
        "dropped": len(first) - len(fixed),
        "smaller": sum(v > final[i] for i, v in fixed.items()),
        "larger": sum(v < final[i] for i, v in fixed.items()),
        "paired_pass": int(calls["paired"] == [target] * 3),
        "paired_requirement": closes(calls["paired"]),
    }
    for r in links:
        ensure(r["record"] == summary["record"], "different source identity")
        output["links.tsv"].append(
            {
                "case": case,
                "layer": r["layer"],
                "node": r["node"],
                "clade": r["clade"],
                "block": r["block"],
                "cause_block": r["cause_block"],
            }
        )
    for operation, x, y in (("break", fixed, final), ("restore", final, fixed)):
        restore = operation == "restore"
        chosen = []
        for h in ("0", "1"):
            a = subset(h, x)
            b = subset(h, y)
            coordinates = list(a)
            picks = minimum(tuple(a.values()), tuple(b.values()), restore)
            swapped = (
                tuple(coordinates[i] for i in picks) if picks is not None else None
            )
            chosen.append(swapped)
            proof = vectors(case, operation, target, a, b, swapped, loci, output)
            output["minimum.tsv"].append(
                dict(case=case, operation=operation, half=h, **proof)
            )
        if restore:
            combined = None if None in chosen else tuple(sorted(chosen[0] + chosen[1]))
        else:
            combined = min(
                (v for v in chosen if v is not None), key=lambda v: (len(v), v)
            )
        if combined is not None:
            switched = {i: y[i] if i in combined else v for i, v in x.items()}
            ok = all(2 * worst(subset(h, switched))[1] > 1 for h in ("all", "0", "1"))
            ensure(ok == restore, "non-joint witness")
        summary[operation + "_n"] = "" if combined is None else len(combined)
        summary[operation + "_loci"] = (
            "" if combined is None else ",".join(loci[i] for i in combined)
        )
    output["cases.tsv"].append(summary)


def compute():
    profiles = {key(r): r for r in rows(source(DATA, "profiles.tsv"))}
    groups = defaultdict(list)
    for r in rows(source(DATA, "markers.tsv.gz")):
        groups[key(r)].append(r)
    links = defaultdict(list)
    for r in rows(source(PREVIOUS / "witness", "votes.tsv.gz")):
        if r["coverage"] == "measured":
            links[
                r["panel"], r["cause"], r["unit"], r["question"], r["withdrawn"]
            ].append(r)
    ensure(
        links.keys()
        == groups.keys()
        == {k for k, r in profiles.items() if r["method"] == "recount"},
        "measurable comparison universe",
    )
    output = defaultdict(list)
    for ix, k in enumerate(sorted(groups), 1):
        analyze(
            f"m{ix:02}",
            k,
            groups[k],
            profiles[(*k[:-1], "")],
            profiles[k],
            links[k],
            output,
        )
    stats = Counter(r["paired_pass"] for r in output["cases.tsv"])
    summary = {
        "version": VERSION,
        "cases": len(groups),
        "links": len(output["links.tsv"]),
        "paired_pass": stats[1],
        "paired_failure": stats[0],
    }
    return {k: tsv(v) for k, v in output.items()} | {"summary.json": dump(summary)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(deliver(args.out or RESULTS, compute(), args.out is None))
