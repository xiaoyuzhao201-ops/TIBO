"""G63. Separately grade both registration sets and exactly shared four-leaf projections."""

import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .eminium_old import COLORS, COUNT, HOME, JOINT, VERSION, T, X, Y
from .historical_results import grade
from .systematics import dump, ensure, rows, tsv

RESULTS = HOME / "results"
VIEWS = ("kew", "z24", "paired")
POLICIES = ("all", "omit")
SCOPES = (
    "literal",
    "code_only",
    "extended",
    "both_literal",
    "both_code",
    "both_extended",
    "gained_code",
)
DROP = (0, *sorted(X | Y))


def read(d, name):
    return rows(source(d, name + ".tsv.gz"))


def load(d):
    coverage = {}
    series = defaultdict(dict)
    for line in read(d, "coverage"):
        k = line["policy"], line["view"], int(line["position"])
        ensure(k not in coverage, "repeated visibility row")
        coverage[k] = line
    ensure(len(coverage) == 2118, "coverage axis")
    for table, cols in (("own", COLORS), ("joint", JOINT)):
        for r in read(d, table):
            k = r["policy"], r["view"], int(r["position"])
            p = coverage[k]
            pair = int(r["a"]), int(r["c"])
            terms = tuple(int(r[x]) for x in cols)
            ensure(
                pair not in series[k]
                and p["locus"] == r["locus"]
                and min(terms) >= 0
                and sum(terms) == int(p["d"])
                and (table == "joint") == (r["view"] == "paired"),
                "bad four-leaf cell",
            )
            series[k][pair] = terms
    for k, p in coverage.items():
        present = {int(x) for x in p["refs"].split(",") if x}
        ensure(
            len(present & X) == int(p["a"])
            and len(present & Y) == int(p["c"])
            and present <= X | Y,
            "appearance count",
        )
        pairs = (
            set(product((X & present) | ({T} if p["proxy"] == "1" else set()), Y & present))
            if p["e"] == "1" and int(p["d"])
            else set()
        )
        ensure(series[k].keys() == pairs, "missing or superfluous pair")
        if k[0] == "omit":
            full = series["all", *k[1:]]
            for a, v in series[k].items():
                ensure(
                    all(x <= y for x, y in zip(v, full[a], strict=True)),
                    "removal gained a direction",
                )
        if k[1] == "paired":
            for pair, vec in series[k].items():
                for side, targets in enumerate(margins(vec)):
                    own = series[k[0], VIEWS[side], k[2]][pair]
                    ensure(
                        all(n <= z for n, z in zip(targets, own, strict=True)),
                        "paired subset exceeds own count",
                    )
    return coverage, series


def margins(vec):
    ensure(len(vec) == 16, "incomplete paired vector")
    return tuple(sum(vec[4 * i : 4 * i + 4]) for i in range(4)), tuple(
        sum(vec[i::4]) for i in range(4)
    )


def select(cells, scope, drop=0):
    core, proxy = [], []
    for (a, c), v in cells.items():
        if drop in (a, c):
            continue
        (proxy if a == T else core).append(v)
    ok = core and proxy
    return {
        "literal": core,
        "code_only": proxy,
        "extended": core + proxy,
        "both_literal": core if ok else [],
        "both_code": proxy if ok else [],
        "both_extended": core + proxy if ok else [],
        "gained_code": [] if core else proxy,
    }[scope]


def profiles(coverage, series):
    output = defaultdict(list)
    for policy, view in product(POLICIES, VIEWS):
        for drop in DROP if view == "paired" else (0,):
            for scope in SCOPES if not drop else ("literal",):
                key = dict(policy=policy, view=view, scope=scope, drop=drop)
                entries = defaultdict(list)
                joint = []
                for j in range(353):
                    code = policy, view, j
                    r = coverage[code]
                    values = select(series[code], scope, drop)
                    if not values:
                        continue
                    counts = tuple(map(sum, zip(*values, strict=True)))
                    ensure(sum(counts) == int(r["d"]) * len(values), "marginal denominator")
                    if view == "paired":
                        vectors = zip(VIEWS[:2], margins(counts), strict=True)
                        joint.append((j, counts))
                    else:
                        vectors = [(view, counts)]
                    for col, v in vectors:
                        entries[col].append((j, r["locus"], v))
                        output["sites"].append(
                            key
                            | dict(
                                tree=col,
                                position=j,
                                locus=r["locus"],
                                **dict(zip(COLORS, v, strict=True)),
                            )
                        )
                if view == "paired":
                    for part in ("all", "even", "odd"):
                        selected = [
                            c for j, c in joint if part == "all" or j % 2 == int(part == "odd")
                        ]
                        pooled = (
                            tuple(map(sum, zip(*selected, strict=True))) if selected else (0,) * 16
                        )
                        output["paired.tsv"].append(
                            key
                            | dict(
                                part=part,
                                n=len(selected),
                                quartets=sum(pooled),
                                different=sum(x for i, x in enumerate(pooled) if i % 5),
                                resolved_changes=sum(
                                    x
                                    for k, x in zip(JOINT, pooled, strict=True)
                                    if k[0] != k[1] and "U" not in k
                                ),
                                **dict(zip(JOINT, pooled, strict=True)),
                            )
                        )
                for col in VIEWS[:2] if view == "paired" else (view,):
                    vector = entries[col]
                    outcome, details = grade(vector)
                    meta = key | dict(tree=col)
                    output["grades.tsv"].append(
                        meta | dict(quartets=sum(sum(v) for j, g, v in vector), **outcome)
                    )
                    output["details"].extend(meta | entry for entry in details)
    return output


def calculate(counts=COUNT):
    coverage, series = load(counts)
    output = profiles(coverage, series)
    index = {
        (r["policy"], r["view"], r["drop"], r["tree"], r["scope"]): r for r in output["grades.tsv"]
    }
    for k in index:
        policy, view, drop, tree, scope = k
        if drop or scope != "extended":
            continue

        def num(label, how):
            return index[(*k[:-1], label)][how]

        for field in ("n", "quartets", "n_even", "n_odd"):
            ensure(
                num("extended", field)
                == num("literal", field)
                + num("gained_code", field)
                + (num("both_code", field) if field == "quartets" else 0),
                "wrong proxy scope",
            )
            ensure(
                num("code_only", field) == num("gained_code", field) + num("both_code", field),
                "bad proxy partition",
            )
    summary = dict(
        version=VERSION, rows={k: len(v) for k, v in output.items()}, scopes=SCOPES, drops=DROP
    )
    return {(k if k.endswith(".tsv") else k + ".tsv.gz"): tsv(v) for k, v in output.items()} | {
        "summary.json": dump(summary)
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts", type=Path, default=COUNT)
    cli.add_argument("--out", type=Path)
    a = cli.parse_args()
    print(deliver(a.out or RESULTS, calculate(a.counts), not a.out))
