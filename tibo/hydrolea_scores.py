"""G38. Equal-locus comparisons of two materials under fixed visibility rules."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

from .benchmark import deliver
from .early_counts import G33, GENES, SIGNALS
from .early_decisions import PROFILES as EARLY
from .hydrolea_counts import (
    BOTH,
    DIRECT,
    ENDPOINTS,
    MAIN,
    PAIR_FIELDS,
    STATES,
    decode,
    independent,
    totals,
)
from .hydrolea_input import CELLS, HOME, MODELS, VERSION, Design, K
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv
from .window_counts import decimal, exact

RESULTS = HOME / "results"
SAMPLES = (*ENDPOINTS, "pool")
PARTS = ("all", "half0", "half1")
REVERSE = {"xy", "yz"}


def collection(folder=CELLS):
    verify_files(folder, ("summary.json", "switches.tsv.gz"))
    d = Design()
    valid = set(d.markers())
    common = independent(DIRECT)
    series = defaultdict(list)
    for r in rows(folder / "switches.tsv.gz"):
        key = (r["scope"], r["version"], r["test"])
        i = len(series[key])
        ensure(key in valid and i < len(GENES) and r["gene"] == GENES[i], "mismatched switch row")
        cell = decode(r)
        if key[0] in BOTH:
            ensure(
                common.pop((r["gene"], *key)) == (*cell[:5], sum(cell[13:]), *cell[13:]),
                "independent cell differs",
            )
        series[key].append((i, cell))
    ensure(
        not common
        and series.keys() == valid
        and all(len(x) == len(GENES) for x in series.values()),
        "incomplete table",
    )
    return series


def entries(data, sample, paired):
    ensure(sample in SAMPLES, "unknown material")
    result = []
    for i, cell in data:
        if paired and not cell[1] * cell[2]:
            continue
        votes = (
            cell[5:9]
            if sample == ENDPOINTS[0]
            else cell[9:13]
            if sample == ENDPOINTS[1]
            else totals(cell)[4:]
        )
        if sum(votes):
            result.append((i, votes))
    return result


def resolution(x, y):
    if "missing" in (x, y):
        return "missing"
    if x in REVERSE or y in REVERSE:
        if x == y:
            return "same_counter"
        return "different_counters" if x in REVERSE and y in REVERSE else "one_counter"
    if x == y == "xz":
        return "both_support"
    if x == "xz" or y == "xz":
        return "one_support"
    return "neither"


def transitions(data, part):
    ensure(part in PARTS, "unknown locus subset")
    shared = [(i, c) for i, c in data if sum(c[13:]) and (part == "all" or i % 2 == int(part[-1]))]
    grades = [exact(entries(shared, endpoint, True))[0] for endpoint in ENDPOINTS]
    size = len(shared)
    n = [sum(c[13:]) for _, c in shared]
    check = {"part": part, "usable": size, "choices": sum(n)}
    for label, grade in zip(ENDPOINTS, grades):
        check["vote_" + label] = grade["vote"]
        for k in SIGNALS:
            check[k + "_" + label] = grade["unresolved" if k == "u" else k]
            if k != "u":
                check["low_" + k + "_" + label] = grade["min_" + k]
    common = lcm(*n)
    factors = [common // k for k in n]
    weighted = [sum(c[j + 13] * w for (_, c), w in zip(shared, factors)) for j in range(16)]
    ensure(sum(weighted) == size * common, "wrong weighted total")
    for k, value in zip(PAIR_FIELDS, weighted):
        check["mean_" + k] = decimal(Fraction(value, size * common)) if size else ""
    check["result"] = resolution(*(r["vote"] for r in grades))
    for label, pick in (
        ("stable", lambda x, y: x == y),
        ("switch", lambda x, y: x != y and "U" not in (x, y)),
        ("to_u", lambda x, y: x != "U" and y == "U"),
        ("from_u", lambda x, y: x == "U" and y != "U"),
    ):
        target = [j + 13 for j, s in enumerate(STATES) if pick(*s)]
        ints = [sum(c[j] for j in target) for _, c in shared]
        num = [m * w for m, w in zip(ints, factors)]
        check[label + "_n"] = sum(ints)
        check[label] = decimal(Fraction(sum(num), common * size)) if size else ""
        check["min_" + label] = (
            decimal(Fraction(sum(num) - max(num), common * (size - 1))) if size > 1 else ""
        )
    ensure(
        sum(check[k + "_n"] for k in ("stable", "switch", "to_u", "from_u")) == sum(n),
        "unassigned changes",
    )
    return check


def compare_direct(data):
    companion = {}
    for r in rows(DIRECT.parent / "profiles.tsv"):
        key = (
            "34" if r["panel"] == "34" else MAIN,
            r["version"] if r["version"] in K else MODELS[2],
            r["test"],
            r["part"],
        )
        ensure(key not in companion, "duplicate independent grade")
        companion[key] = r
    for d in data:
        if d["scope"] not in BOTH:
            continue
        check = companion.pop((d["scope"], d["version"], d["test"], d["part"]))
        for k, v in check.items():
            if k not in ("panel", "version"):
                ensure(str(d[k]) == v, "independent grading mismatch " + k)
    ensure(not companion, "missing independent grade")


def g33_replay(profiles):
    original = {(r["test"], r["window"], r["side"]): r for r in rows(G33 / "counts/panels.tsv.gz")}
    checked = 0
    for r in profiles:
        if r["scope"] in ("34", *K) and r["window"] == "native" and r["sample"] == "pool":
            previous = original[
                r["test"],
                "M" if r["scope"] == "34" else "N",
                "left" if r["version"] == "4.0" else "right",
            ]
            ensure(
                all(str(r[k]) == v for k, v in previous.items() if k not in ("side", "window")),
                "changed G33 profile",
            )
            checked += 1
    ensure(checked == 24, "incomplete G33 coverage")


def panels():
    full = []
    paired = []
    origins = []
    for (scope, v, key), data in collection().items():
        label = {"scope": scope, "version": v, "test": key}
        for paired_only in (False, True):
            for s in SAMPLES:
                votes = entries(data, s, paired_only)
                full.append(
                    dict(
                        **label,
                        window="paired" if paired_only else "native",
                        sample=s,
                        choices=sum(sum(t) for _, t in votes),
                        **exact(votes)[0],
                    )
                )
        for part in PARTS:
            paired.append(dict(**label, **transitions(data, part)))
        origins.append(
            dict(
                **label,
                **{
                    k: sum(bool(c[j]) for i, c in data)
                    for j, k in enumerate(("x", "z1", "z2", "y", "d"))
                },
                both=sum(c[1] * c[2] for i, c in data),
                only_a=sum(c[1] and not c[2] for i, c in data),
                only_b=sum(c[2] and not c[1] for i, c in data),
                eligible=sum(bool(sum(c[13:])) for i, c in data),
            )
        )
    compare_direct(paired)
    g33_replay(full)
    return full, paired, origins


def run(out=RESULTS, verify=True):
    full, paired, origins = panels()
    main = [r for r in paired if r["scope"] in BOTH]
    focus = [r for r in main if r["part"] == "all"]
    tests = {r["test"] for r in focus}
    prior = [r for r in rows(EARLY / "scores.tsv.gz") if r["test"] in tests]
    ensure(len(focus) == 30 and len(prior) == 48, "wrong focus")
    summary = {
        "version": VERSION,
        "counts": check_file(CELLS / "manifest.json"),
        "primary": dict(Counter(r["result"] for r in focus)),
        "half": dict(Counter(r["result"] for r in main if r["part"] != "all")),
        "main_triples": {
            b: sum(r["choices"] for r in focus if r["scope"] == b and r["version"] == "3.0")
            for b in BOTH
        },
        "by_scope": {
            s: dict(Counter(r["result"] for r in paired if r["scope"] == s and r["part"] == "all"))
            for s in Design().scopes
        },
    }
    return deliver(
        out,
        {
            "profiles": full,
            "switches": paired,
            "visibility": origins,
            "contexts.tsv": tsv(Design().context),
            "primary.tsv": tsv(focus),
            "g37.tsv": tsv(prior),
            "summary.json": dump(summary),
        },
        verify,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(run(a.out or RESULTS, a.out is None))
