"""G62. Audit continuous positive cost ratios and realize exact G40 crossover trees."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .character import compact, frontiers, regimes
from .choice_histories import applies, evaluate, sweep
from .histories import load
from .placement_results import observations
from .reference_query import read
from .resolution_domains import enumerate_trees
from .resolution_inverse import Inverse, parse
from .resolution_results import HOME, VERSION, spaces
from .resolution_unique import distinct, merge
from .resolution_witness import replace, skeleton, witness
from .systematics import dump, ensure, tsv

OUTPUT = HOME / "thresholds"
INDEPENDENT = HOME / "independent"
CONDITION = ("panel", "layer", "representative", "treatment", "root")


def key(row):
    return tuple(row[k] for k in CONDITION)


def decode(r):
    if r["lower"] == "-":
        ensure(r["upper"] == "-", "wrong unavailable bound")
        return None
    a = Fraction(r["lower"])
    b = None if r["upper"] == "inf" else Fraction(r["upper"])
    ensure(a >= 0 and (b is None or b >= a and b > 0), "invalid interval")
    return a, b


def distribution(folder, measure):
    intervals = defaultdict(Counter)
    for r in read(folder / measure, "intervals"):
        span = decode(r)
        bucket = intervals[key(r)]
        n = int(r[measure])
        ensure(span not in bucket and n > 0, "duplicate support interval")
        bucket[span] = n
    return intervals


def weighted(bucket, point):
    return sum(n for k, n in bucket.items() if k and applies(point, *k))


def check_table(folder, measure, intervals):
    recorded = {}
    rows = read(folder / measure, "one_gain")
    for r in rows:
        k = key(r), decode(r), int(r["point"])
        ensure(k not in recorded, "duplicate threshold segment")
        recorded[k] = int(r[measure])
    for k, group in intervals.items():
        boundary = {a for span in group if span for a in span if a}
        for a, b, r, point in sweep(boundary):
            ensure(
                recorded.pop((k, (a, b), point)) == weighted(group, r),
                "missing open segment or endpoint",
            )
    ensure(not recorded, "unexpected thresholds")


def threshold_terms(entries):
    labels = {}
    for name, target in (("any", lambda n: n > 0), ("all", lambda n: n == sum(entries.values()))):
        intervals = []
        points = {p for span in entries if span for p in span if p}
        for a, b, r, is_point in sweep(points):
            if target(weighted(entries, r)):
                if intervals and intervals[-1][1] == a:
                    intervals[-1] = (intervals[-1][0], b)
                else:
                    intervals.append((a, b))
        labels[name + "_support"] = (
            "|".join(f"{a},{b if b is not None else 'inf'}" for a, b in intervals) or "-"
        )
    return labels


def extreme(upper):
    ensure(
        upper and None not in upper and all(lo > 0 and hi is None for lo, hi in upper),
        "expected finite entry thresholds",
    )
    return sorted(a for a, b in upper)


def one_example(parts, obs, r, expected, incidence, treecount):
    """At a crossing the newly admitted trees must have a tie at distinct slopes."""
    rates = r.numerator, r.denominator
    ordinary, _, _ = enumerate_trees(parts[0], obs, rates)
    counts = distinct(merge(parts), obs, rates)["0"]
    rows = ordinary["0"]
    ensure(rows.keys() == counts.keys(), "wrong reachable events at crossing")
    tied = []
    for k in sorted(rows):
        gains = {i for z, i, j in k[1]}
        if 1 in gains and max(gains) > 1:
            tied.append(k)
    ensure(tied, "missing boundary tie")
    ensure(
        sum(rows[k][0] for k in tied) == incidence[(r, None)]
        and sum(counts[k] for k in tied) == treecount[(r, None)],
        "wrong newly tied population",
    )
    for table, is_tree in ((incidence, False), (treecount, True)):
        total = sum(
            counts[k] if is_tree else rows[k][0] for k in rows if any(g == 1 for z, g, l in k[1])
        )
        ensure(total == weighted(table, r), "wrong tree count at exact threshold")
    target = tied[0]
    i = rows[target][1]
    source, trail = skeleton(parts[0], obs, rates, i)
    text = witness(source, trail, obs, rates, "0", target)
    tree = parse(text)
    multiplicity, region, owners = Inverse(parts).recover(tree)
    front = frontiers(replace(tree, {u: obs.get(u) for u in source.leaf}))
    boundary = [(a, b) for z, g, l, a, b in regimes(front, "0") if g == 1]
    ensure(boundary == [(str(r), "inf")], "wrong one-gain regime in example")
    knots = {Fraction(x) for z, g, l, a, b in regimes(front, "0") for x in (a, b) if x != "inf"}
    low = max({n for n in knots if n < r} | {Fraction()})
    probes = [(low + r) / 2, r, r + 1]
    out = {}
    for name, p in zip(("before", "at", "after"), probes, strict=True):
        raw, ops = evaluate(front, "0", p)
        out[name + "_r"] = str(p)
        out[name + "_score"] = str(raw)
        out[name + "_optima"] = compact(ops)
        gains = {g for z, g, l in ops}
        ensure(
            (
                min(gains) > 1
                if name == "before"
                else min(gains) == 1 < max(gains)
                if name == "at"
                else gains == {1}
            ),
            "crossing directions disagree",
        )
    identifier = "q62-" + sha256(text.encode()).hexdigest()[:20]
    return dict(
        limit=expected,
        ratio=str(r),
        pairs=incidence[r, None],
        trees=treecount[r, None],
        placement=i,
        tree=identifier,
        multiplicity=multiplicity,
        **out,
    ), dict(id=identifier, newick=text)


def generate(chen, folder=INDEPENDENT):
    original = load(chen)
    data = {measure: distribution(folder, measure) for measure in ("pairs", "trees")}
    for measure, intervals in data.items():
        check_table(folder, measure, intervals)
    pairs, trees = data["pairs"], data["trees"]
    ensure(pairs.keys() == trees.keys() and len(pairs) == 1776, "missing continuous control")
    summaries = []
    for k, a in pairs.items():
        b = trees[k]
        ensure(
            a.keys() == b.keys() and b <= a and threshold_terms(a) == threshold_terms(b),
            "different support envelope",
        )
        summaries.append(
            dict(zip(CONDITION, k, strict=True))
            | threshold_terms(b)
            | dict(
                intervals=len(b),
                pairs=sum(a.values()),
                trees=sum(b.values()),
                never_pairs=a[None],
                never_trees=b[None],
            )
        )
    samples = []
    cases = []
    for (panel, layer, rep), parts in spaces():
        if panel != "g40" or rep:
            continue
        k = panel, layer, rep, "native", "0"
        limits = extreme(trees[k])
        obs = observations(original["g28_" + layer], "native")
        for name, r in (("first", limits[0]), ("last", limits[-1])):
            row, sample = one_example(parts, obs, r, name, pairs[k], trees[k])
            cases.append(dict(layer=layer, **row))
            samples.append(sample)
    ensure(len({r["id"] for r in samples}) == len(samples) == 4, "missing example")
    return {
        "crossings.tsv": tsv(cases),
        "examples.tsv.gz": tsv(samples),
        "support.tsv.gz": tsv(summaries),
        "summary.json": dump(
            dict(version=VERSION, conditions=len(summaries), crossings=len(cases))
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--chen", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or OUTPUT, generate(a.chen), not a.out))
