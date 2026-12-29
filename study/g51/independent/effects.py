"""G51. Exact positive-cost intervals and paired location effects within G48 domains."""

import argparse
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path

from study.g40.constraints.history import check, read
from study.g40.constraints.storage import Tables, destination, digest
from study.g42.independent.scores import ROOTS

from .audit import HERE
from .branch import inserted
from .example import check_archive, get_front, value
from .replay import BLOCK, describe


def interval(g, loss, others, minimum=0):
    """Intersect the pairwise linear half-spaces with r > 0, retaining ties."""
    lo, hi = minimum, None
    for a, b in others:
        if g == a:
            if loss > b:
                return None
            continue
        bound = Fraction(b - loss, g - a)
        if g < a:
            lo = max(lo, bound)
        elif hi is None or bound < hi:
            hi = bound
    if hi is not None and (hi <= 0 or lo > hi):
        return None
    return lo, hi


def windows(front, root):
    states = (0, 1) if root == "free" else (int(root),)
    allowed = [x for r in states for x in front[r]]
    rows = []
    for r in states:
        for g, loss in front[r]:
            result = interval(g, loss, allowed)
            if result is not None:
                lo, hi = result
                rows.append((r, g, loss, lo, hi if hi is not None else "inf"))
    check(any(r[-2] == 0 for r in rows) and any(r[-1] == "inf" for r in rows), "gap")
    for a, b in ((1, 1), (2, 1), (1, 2)):
        chosen = [
            f"{r},{g},{loss}"
            for r, g, loss, lo, hi in rows
            if lo * b <= a and (hi == "inf" or hi * b >= a)
        ]
        check("|".join(chosen) == value(front, root, a, b)[1], "interval ties")
    return rows


@cache
def onset(front, k, root):
    """First positive ratio at which any two different K can differ, minimum k."""
    check(k > 1 and root in ("1", "free"), "need measurable K")
    if root == "1":
        y = Fraction(k - 1)
    else:
        baseline = [(g + 1, loss) for g, loss in front[0]]
        first = [
            reach[0]
            for g, loss in front[1]
            if (reach := interval(g, loss + k - 1, baseline, Fraction(k - 1)))
            is not None
        ]
        check(first, "no finite first ratio")
        y = min(first)
    q = value(inserted(front, k), root, y.numerator, y.denominator)
    s = value(inserted(front, k + 1), root, y.numerator, y.denominator)
    check(q[0] == s[0] and q[1] != s[1], "first difference must be a tie")
    return y


def group_rows(name):
    entries = defaultdict(list)
    for r in read(HERE / (name + ".tsv.gz")):
        key = r["panel"], r["layer"], r["treatment"], int(r["mask"])
        if name == "basis":
            item = get_front(r["front0"], r["front1"])
        else:
            item = tuple(map(int, r["losses"].split(",")))
        entries[key].append((item, int(r["count"])))
    return entries


def paired(study, files):
    ranges = defaultdict(dict)
    for r in read(study / "g48/domains/domains.tsv.gz"):
        check(r["block"] in ("", BLOCK), "another variable inside scope")
        ranges[r["panel"], r["layer"]][r["domain"]] = (
            r["owners"].split(",") if r["owners"] else [],
            int(r["placements"]),
        )
    paths = group_rows("paths")
    actual = group_rows("basis")
    summary, dist = [], []
    rates = defaultdict(Counter)
    totals = Counter()
    expected = {}
    old = set()
    for r in read(HERE / "subsets.tsv.gz"):
        k = (r["panel"], r["layer"], r["treatment"], int(r["mask"]))
        owners = r["owners"].split(",")
        trial = paths.pop(k)
        bases = actual.pop(k)
        old.update(front for front, w in bases)
        check(
            sum(n for a, n in trial) == int(r["inside"])
            and sum(n for a, n in bases) == int(r["outside"]),
            "inside and outside totals",
        )
        for scope, (available, count) in ranges[k[:2]].items():
            idx = (
                tuple(range(len(owners)))
                if available == ["*"]
                else tuple(owners.index(x) for x in available)
            )
            key = (*k[:3], scope)
            expected[key] = len(idx), count
            if not idx:
                totals[key] += 0
                continue
            distribution = Counter()
            for values, w in trial:
                local = [values[i] for i in idx]
                least = min(local)
                distribution[least if max(local) > least else None] += w
            for x, n in distribution.items():
                for front, b in bases:
                    total = n * b
                    totals[key] += total
                    if x is not None:
                        for root in ("1", "free"):
                            rates[key, root][onset(front, x, root)] += total
    check(not paths and not actual, "unused supports")
    for key, number in totals.items():
        n_scope, count = expected[key]
        check(number * n_scope == count, "G48 domain weight")
        for root in ROOTS:
            series = rates[key, root]
            summary.append(
                (
                    *key,
                    root,
                    n_scope,
                    number,
                    number - series.total(),
                    series.total(),
                    min(series, default=""),
                    max(series, default=""),
                )
            )
            dist.extend((*key, root, first, n) for first, n in sorted(series.items()))
    cols = "panel layer treatment domain root "
    files.table(
        "paired.tsv", cols + "owners layouts invariant different first last", summary
    )
    files.table("onsets.tsv.gz", cols + "first layouts", dist)
    return old


def positive(study, files, old):
    observed = Counter()
    fronts = set()
    for r in read(HERE / "frontiers.tsv.gz"):
        fronts.add(get_front(r["front0"], r["front1"]))
    reference = Counter(
        tuple(r.values())
        for r in read(study / "g48/results/intervals.tsv.gz")
        if get_front(r["front0"], r["front1"]) in old
    )

    def produce():
        for front in sorted(fronts):
            for root in ROOTS:
                for row in windows(front, root):
                    item = (*describe(front), root, *row)
                    if front in old:
                        observed[tuple(map(str, item))] += 1
                    yield item

    files.table(
        "intervals.tsv.gz",
        "front0 front1 root state gains losses lower upper",
        produce(),
    )
    check(reference == observed, "G48 positive ratios")
    print(len(fronts), "independent frontiers", len(observed), "prior intervals")


def run(study, out):
    destination(out)
    check_archive(HERE)
    files = Tables(HERE, out)
    old = paired(study, files)
    positive(study, files, old)
    other = study / "g51/results"
    if (other / "frontiers.tsv.gz").exists():
        with (
            gzip.open(HERE / "frontiers.tsv.gz", "rb") as f,
            gzip.open(other / "frontiers.tsv.gz", "rb") as g,
        ):
            check(next(f) == next(g) and sorted(f) == sorted(g), "owner comparison")
        check(
            files.manifest[-1][2] == digest(other / "intervals.tsv.gz"),
            "positive-cost intervals",
        )
        print("main owner and interval tables matched")
    files.table("effects_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, default=HERE.parents[1])
    cli.add_argument("--out", type=Path)
    a = cli.parse_args()
    run(a.study, a.out)
