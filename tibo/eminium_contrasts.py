"""G63. Lost loci and changed within-locus shares on the same four-leaf intersection."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from .benchmark import deliver
from .eminium_comparison import POLICIES, RESULTS, VIEWS, load, margins, read
from .eminium_old import COLORS, COUNT, HOME, VERSION, T, X, Y
from .historical_results import grade
from .systematics import dump, ensure

WINDOWS = HOME / "windows"
SIDES = VIEWS[:2]


def nonempty(items):
    for n in range(len(items), 0, -1):
        yield from combinations(sorted(items), n)


def tag(x, c):
    return dict(a=",".join(map(str, x)), c=",".join(map(str, c)))


def decomposition(before, common, after):
    if any(not row for row in (before, common, after)):
        return "", "", "", 0
    a, b, c = map(Fraction, (before, common, after))
    first, second = b - a, c - b
    ensure(first + second == c - a, "window identity")
    return str(first), str(second), str(c - a), int(first * second < 0)


def summarize(steps):
    for u, v, w in zip(*steps, strict=True):
        ensure(
            u["part"] == v["part"] == w["part"] and v["n"] == w["n"] <= u["n"], "different overlap"
        )
        for code in COLORS:
            row = dict(part=u["part"], direction=code, n=u["n"], kept=v["n"])
            for name, sample in zip(("before", "common", "after"), (u, v, w), strict=True):
                row[name + "_vote"] = sample["vote"]
                for col in ("mean", "min"):
                    row[name + "_" + col] = sample[col + "_" + code]
            for col in ("mean", "min"):
                parts = decomposition(*(s[col + "_" + code] for s in (u, v, w)))
                for name, value in zip(("lost", "weight", "total", "oppose"), parts, strict=True):
                    row[name + "_" + col] = value
            yield row


def project(cells, x, c):
    values = [v for (a, b), v in cells.items() if a in x and b in c]
    if not values:
        return None
    return margins(tuple(map(sum, zip(*values, strict=True))))


def calculate(counts=COUNT, results=RESULTS):
    coverage, series = load(counts)
    out = defaultdict(list)
    control = {
        (r["policy"], int(r["drop"]), r["tree"], r["part"]): r
        for r in read(results, "details")
        if r["view"] == "paired" and r["scope"] == "literal"
    }
    for mode in POLICIES:
        cells = {
            j: row
            for (p, v, j), row in series.items()
            if p == mode and v == "paired" and any(a != T for a, c in row)
        }
        order = sorted(cells)
        names = {j: coverage[mode, "paired", j]["locus"] for j in order}
        prior = {j: project(cells[j], X, Y) for j in order}

        def entries(table, h):
            return [(j, names[j], table[j][h]) for j in order if table.get(j)]

        full = [grade(entries(prior, h)) for h in (0, 1)]
        for x, c in product(nonempty(X), nonempty(Y)):
            present = {j: project(cells[j], x, c) for j in order}
            limited = {j: prior[j] for j in order if present[j]}
            omitted = (X | Y) - set(x) - set(c)
            settings = dict(policy=mode, **tag(x, c))
            for h, tree in enumerate(SIDES):
                conf = dict(**settings, tree=tree)
                for j in order:
                    prev = prior[j][h]
                    cur = present[j][h] if present[j] else None
                    item = dict(
                        position=j,
                        locus=names[j],
                        kept=int(bool(cur)),
                        n=sum(prev),
                        after_n=sum(cur) if cur else "",
                    )
                    for code, v, w in zip(COLORS, prev, cur or ("",) * 4, strict=True):
                        item["before_" + code] = v
                        item["after_" + code] = w
                        item["change_" + code] = (
                            str(Fraction(w, sum(cur)) - Fraction(v, sum(prev))) if cur else ""
                        )
                    out["loci"].append(conf | item)
                blocks = full[h], grade(entries(limited, h)), grade(entries(present, h))
                for step, (stats, details) in zip(
                    ("before", "common", "after"), blocks, strict=True
                ):
                    out["steps"].append(conf | dict(step=step) | stats)
                    if step == "after" and len(omitted) <= 1:
                        for item in details:
                            ref = control.pop((mode, next(iter(omitted), 0), tree, item["part"]))
                            ensure(
                                all(str(v) == ref[k] for k, v in item.items()),
                                "different single deletion",
                            )
                for row in summarize([details for result, details in blocks]):
                    out["effects"].append(conf | row)
    ensure(not control and len(out["steps"]) == 540, "scope or number of windows")
    return dict(out) | {
        "summary.json": dump(dict(version=VERSION, rows={k: len(v) for k, v in out.items()}))
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--results", type=Path, default=RESULTS)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or WINDOWS, calculate(a.counts, a.results), not a.out))
