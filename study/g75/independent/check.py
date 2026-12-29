"""G75. Verify both extrema using exact attainable (maximum, sum) states, not greedy order."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import chain
from math import lcm
from pathlib import Path

from study.g40.constraints.history import check, read, verified
from study.g66.independent.check import STUDY
from study.g69.independent.check import tables

INPUT = STUDY / "g72/independent/materials"


def frontier(values, raise_floor):
    """Dominance holds under any common future extension, including a new maximum."""
    result = {}
    best = None
    for top in sorted(values, reverse=not raise_floor):
        total = values[top]
        if best is None or (total > best if raise_floor else total < best):
            result[top] = total
            best = total
    return result


def count_switches(items, restore):
    scale = lcm(*(v.denominator for v in chain.from_iterable(items)))
    limits = (len(items) - 1) * scale
    a = [(int(x * scale), int(y * scale)) for x, y in items]
    states = [{0: 0}]
    for x, y in a:
        cost = [{} for _ in range(len(states) + 1)]
        for j, possible in enumerate(states):
            for peak, total in possible.items():
                for switch, z in enumerate((x, y)):
                    target = cost[j + switch]
                    p = max(peak, z)
                    n = total + z
                    if p not in target or (n > target[p] if restore else n < target[p]):
                        target[p] = n
        states = [frontier(v, restore) for v in cost]
    for j, possible in enumerate(states):
        if any((2 * (n - p) > limits) == restore for p, n in possible.items()):
            return j
    return None


def vec(r, prefix):
    a = [int(r[prefix + k]) for k in ("a", "b", "c", "unresolved")]
    return [Fraction(n, sum(a)) for n in a[:3]] if sum(a) else None


def validate(src):
    verified(INPUT, "markers.tsv.gz")
    data = tables(src)
    profiles = defaultdict(list)

    def key(row):
        return tuple(row[k] for k in ("panel", "node", "unit", "question", "withdrawn"))

    for r in read(INPUT / "markers.tsv.gz"):
        profiles[key(r)].append(r)
    minimum = {(r["case"], r["operation"], int(r["half"])): r for r in data["minimum"]}
    grades = {(r["case"], r["scope"], r["half"]): r for r in data["grades"]}
    witness = {(r["case"], r["operation"], r["locus"]): r for r in data["switches"]}
    check(len(witness) == len(data["switches"]), "repeated switch")
    totals = Counter()
    for case in data["cases"]:
        items = profiles.pop(key(case))
        tag = case["case"]
        i = "ABC".index(case["direction"])
        paired = {}
        original = {}
        for j, r in enumerate(items):
            check(int(r["position"]) == j, "marker order")
            x, y = vec(r, ""), vec(r, "after_")
            if x:
                original[j] = x
            if y:
                paired[j] = x, y
        check(
            len(paired) == int(case["paired"]) and len(original) == int(case["n"]),
            "coverage",
        )
        by_stage = {
            "original": original,
            "paired": {j: x for j, (x, y) in paired.items()},
            "after": {j: y for j, (x, y) in paired.items()},
        }
        for step, v in by_stage.items():
            for h in ("all", "0", "1"):
                d = {j: t for j, t in v.items() if h == "all" or j % 2 == int(h)}
                g = grades.pop((tag, step, h))
                winners = []
                for k in range(3):
                    seq = sorted((t[k], j) for j, t in d.items())
                    mean = sum(x for x, j in seq[:-1]) / (len(seq) - 1)
                    if 2 * mean > 1:
                        winners.append("ABC"[k])
                    if k == i:
                        omit = next(
                            j for j in d if items[j]["locus"] == g["worst_omission"]
                        )
                        check(
                            d[omit][i] == seq[-1][0] and mean == Fraction(g["floor"]),
                            "incorrect minimum",
                        )
                        check(
                            int(g["passes"]) == (2 * mean > 1)
                            and len(d) == int(g["n"]),
                            "floor threshold",
                        )
                check(("".join(winners) or "mixed") == g["vote"], "grade")
        totals[int(case["paired_pass"])] += 1
        for op in ("break", "restore"):
            up = op == "restore"
            joint = []
            for h in range(2):
                r = minimum.pop((tag, op, h))
                cells = {
                    j: (t[int(up)][i], t[int(not up)][i])
                    for j, t in paired.items()
                    if j % 2 == h
                }
                n = count_switches(list(cells.values()), up)
                check(
                    r["count"] == ("" if n is None else str(n)), "nonminimal marker set"
                )
                selected = set(filter(None, r["markers"].split(",")))
                if n is None:
                    check(
                        not selected and not r["value"] and not r["omit"],
                        "invented witness",
                    )
                    joint.append(None)
                    continue
                check(len(selected) == n, "count")
                switched = {}
                for j, (a, b) in cells.items():
                    k = items[j]["locus"]
                    switched[k] = b if k in selected else a
                    if k in selected:
                        proof = witness.pop((tag, op, k))
                        check(
                            int(proof["position"]) == j
                            and int(proof["half"]) == h
                            and (Fraction(proof["before"]), Fraction(proof["after"]))
                            == (a, b),
                            "switch",
                        )
                omit = switched.pop(r["omit"])
                value = sum(switched.values()) / len(switched)
                check(
                    omit >= max(switched.values())
                    and value == Fraction(r["value"])
                    and (2 * value > 1) == up,
                    "witness verdict",
                )
                joint.append(selected)
            given = set(filter(None, case[op + "_loci"].split(",")))
            if up:
                check(
                    (case[op + "_n"] == "" and not given)
                    if None in joint
                    else given == joint[0] | joint[1],
                    "combined restoration",
                )
            else:
                check(
                    given in joint
                    and len(given) == min(len(v) for v in joint if v is not None),
                    "combined failure",
                )
            check(int(case[op + "_n"] or 0) == len(given), "combined count")
    check(not profiles and not grades and not witness and not minimum, "missing checks")
    print(
        "Verified",
        len(data["cases"]),
        "comparisons,",
        len(data["grades"]),
        "grades,",
        len(data["minimum"]),
        "switching minima and",
        len(data["switches"]),
        "witness rows.",
        dict(totals),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=STUDY / "g75/results")
    validate(parser.parse_args().results)
