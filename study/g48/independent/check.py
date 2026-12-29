"""G48 independent enumeration. With --chen recompute every domain from fixed layouts."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import pairwise
from math import prod
from pathlib import Path

from study.g42.independent.positions import labels
from study.g45.independent.gray import COSTS, ROOTS, TREATMENTS, compact, require
from tibo.benchmark import deliver
from tibo.early_decisions import source
from tibo.systematics import dump, rows

from .catalog import HERE, STUDY, cases
from .fixed import at, describe, enumerate_trees, ranges, thresholds

G42 = STUDY / "g42/results"


@cache
def verify_costs(profile, root):
    """Test all breakpoints and one interior ratio in every open region."""
    intervals = ranges(profile, root)
    cuts = sorted({bound for _, a, b in intervals for bound in (a, b) if bound})
    values = [0, *cuts]
    samples = cuts + [(a + b) / 2 for a, b in pairwise(values)] + [values[-1] + 1]
    for r in samples:
        scores = {(state, g, l): g * r + l for state in ROOTS[root] for g, l in profile[state]}
        best = min(scores.values())
        actual = at(profile, root, r)
        require(
            actual == tuple(sorted(k for k, v in scores.items() if v == best)), "incomplete range"
        )
    return len(samples)


def endpoints(profiles):
    stages = []
    probed = 0
    for x in sorted(profiles):
        a, b = describe(x)
        for root in ROOTS:
            probed += verify_costs(x, root)
            for (s, g, l), low, high in ranges(x, root):
                stages.append(
                    {
                        "front0": a,
                        "front1": b,
                        "root": root,
                        "state": s,
                        "gains": g,
                        "losses": l,
                        "lower": str(low),
                        "upper": "inf" if high is None else str(high),
                    }
                )
    return stages, probed


@cache
def discrete(profile, root, cost):
    a, b = COSTS[cost]
    v = at(profile, root, Fraction(a, b))
    scores = {a * g + b * l for _, g, l in v}
    require(len(scores) == 1, "not tied")
    return next(iter(scores)), compact(v)


def histogram_by_cost(hist, root, cost):
    tally = Counter()
    for x, n in hist.items():
        tally[discrete(x, root, cost)] += n
    return tally


def old_distributions():
    known = defaultdict(Counter)
    for r in rows(source(G42, "spectrum.tsv.gz")):
        k = r["panel"], r["layer"], r["treatment"], r["root"], r["cost"]
        known[k][int(r["score"]), r["optima"]] += int(r["placements"])
    return known


def layout_id(sample, layouts):
    text = ",".join(k + "=" + v for k, v in sorted(sample.items()))
    code = sha256(text.encode("ascii")).hexdigest()
    require(layouts.setdefault(code, text) == text, "layout hash mismatch")
    return code


def identical_distribution(left, right):
    a, b = left.total(), right.total()
    return left.keys() == right.keys() and all(left[k] * b == right[k] * a for k in left)


def compute(chen):
    observed = labels(STUDY, chen)
    expected = old_distributions()
    tables = defaultdict(list)
    catalog = set()
    layouts = {}
    effort = Counter()
    for (panel, layer), space, pivot, domains in cases():
        for treatment in TREATMENTS:
            data, examples, size = enumerate_trees(space, observed[treatment], pivot, domains)
            effort["enumerated"] += size
            for domain, hist in data.items():
                catalog.update(hist)
                common = {"panel": panel, "layer": layer, "domain": domain, "treatment": treatment}
                for profile, n in sorted(hist.items()):
                    a, b = describe(profile)
                    row = {**common, "front0": a, "front1": b, "placements": n}
                    tables["frontiers"].append(row)
                    layout = layout_id(examples[domain, profile], layouts)
                    tables["examples"].append(
                        {**common, "front0": a, "front1": b, "layout": layout}
                    )
                same = identical_distribution(hist, data["deferred"])
                effort["domains"] += 1
                effort["changed"] += int(not same)
                for root in ROOTS:
                    some, all_trees = thresholds(hist, root)
                    tables["thresholds"].append(
                        {
                            **common,
                            "root": root,
                            "earliest": some,
                            "universal": all_trees,
                            "placements": hist.total(),
                            "classes": len(hist),
                            "same_distribution": int(same),
                        }
                    )
                    for cost in COSTS:
                        stats = histogram_by_cost(hist, root, cost)
                        if domain == "deferred":
                            require(
                                expected.pop((panel, layer, treatment, root, cost)) == stats,
                                "G42 mismatch",
                            )
                            effort["old_controls"] += 1
                        for (score, optima), n in sorted(stats.items()):
                            tables["discrete"].append(
                                {
                                    **common,
                                    "root": root,
                                    "cost": cost,
                                    "score": score,
                                    "optima": optima,
                                    "placements": n,
                                }
                            )
            require(data["deferred"].total() == prod(map(len, space.options.values())), "G42 count")
        print(panel, layer, dict(effort), flush=True)
    require(
        not expected and effort["domains"] == 480 and effort["old_controls"] == 864,
        "incomplete controls",
    )
    tables["layouts"] = [{"layout": k, "owners": s} for k, s in sorted(layouts.items())]
    tables["intervals"], effort["tested_ratios"] = endpoints(catalog)
    effort["profiles"] = len(catalog)
    effort["point_only"] = sum(r["lower"] == r["upper"] for r in tables["intervals"])
    tables["summary.json"] = dump(
        {"counts": dict(effort), "rows": {k: len(v) for k, v in tables.items()}}
    )
    return tables


def run(chen, out=None):
    return deliver(out or HERE, compute(chen), out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
