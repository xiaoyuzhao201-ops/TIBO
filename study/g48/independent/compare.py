"""Compare every distribution, breakpoint, open interval and witness against G48."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from study.g42.independent.positions import labels
from study.g45.independent.gray import ROOTS, TREATMENTS, require
from tibo.early_decisions import source
from tibo.systematics import rows

from .catalog import HERE, STUDY, cases
from .fixed import buckets, describe, evaluate, ranges

MAIN = HERE.parent / "results"
CONTEXT = ("panel", "layer", "domain", "treatment")


def read(folder, name):
    return rows(source(folder, name + ".tsv.gz"))


def identifier(r, extra=()):
    return tuple(r[k] for k in (*CONTEXT, *extra))


@cache
def parse(a, b):
    pair = tuple(tuple(tuple(map(int, t.split(","))) for t in line.split("|")) for line in (a, b))
    require(
        (a, b) == describe(pair)
        and all(
            all(g >= 0 and l >= 0 for g, l in side)
            and all(g1 < g2 and l1 > l2 for (g1, l1), (g2, l2) in pairwise(side))
            for side in pair
        ),
        "invalid frontier",
    )
    return pair


def profile(r):
    return parse(r["front0"], r["front1"])


def equal(a, b):
    observed = Counter(tuple(sorted(r.items())) for r in read(HERE, a))
    primary = Counter(tuple(sorted(r.items())) for r in read(MAIN, b))
    require(observed == primary, "different " + a)
    return observed.total()


@cache
def one_at(f, root, r):
    """Compare all admissible affine functions directly at the designated ratio."""
    score = [(g * r + l, g) for s in ROOTS[root] for g, l in f[s]]
    best = min(v for v, _ in score)
    return any(g == 1 and v == best for v, g in score)


def compare_curves(groups):
    reference = {identifier(r, ("root",)): r for r in read(HERE, "thresholds")}
    intervals = defaultdict(list)
    for r in read(MAIN, "one_gain"):
        intervals[identifier(r, ("root",))].append(r)
    count = 0
    for r in read(MAIN, "thresholds"):
        key = identifier(r, ("root",))
        prior = reference.pop(key)
        hist = groups[identifier(r)]
        root = r["root"]
        require(
            int(r["placements"]) == hist.total() == int(prior["placements"])
            and int(r["classes"]) == len(hist) == int(prior["classes"])
            and r["first_any"] == (prior["earliest"] or "none")
            and r["first_all"] == (prior["universal"] or "none"),
            "ratio thresholds",
        )
        cuts = sorted({v for f in hist for _, a, b in ranges(f, root) for v in (a, b) if v})
        require(",".join(map(str, cuts)) == r["breakpoints"], "changed breakpoints")

        def tally(ratio, hist=hist, root=root):
            return sum(n for f, n in hist.items() if one_at(f, root, ratio))

        require(int(r["one_at_equal"]) == tally(1), "one-gain control")
        probes = []
        before = Fraction(0)
        for value in cuts:
            probes.append((str(before), str(value), 0, (before + value) / 2))
            probes.append((str(value), str(value), 1, value))
            before = value
        probes.append((str(before), "inf", 0, before + 1))
        for row, (a, b, point, x) in zip(intervals.pop(key), probes, strict=True):
            require(
                (row["lower"], row["upper"], int(row["point"]), int(row["placements"]))
                == (a, b, point, tally(x)),
                "wrong breakpoint or interval multiplicity",
            )
            count += 1
    require(not (reference or intervals), "missing threshold")
    return count


def examples(folder, spaces, groups, obs):
    independent = folder == HERE
    label, separator = ("layout", "=") if independent else ("example", "/")
    layouts = {}
    for r in read(folder, "layouts" if independent else "examples"):
        text = r["owners"]
        code = sha256(text.encode()).hexdigest()
        key = r[label]
        items = text.split(",")
        require(
            (code if independent else "x48-" + code[:20]) == key and key not in layouts,
            "example layout hash",
        )
        layouts[key] = dict(x.split(separator) for x in items)
        require(len(layouts[key]) == len(items), "repeated example block")
    used = set()
    verified = set()
    cache_inputs = {}
    scores = {}
    for r in read(folder, "examples" if independent else "witnesses"):
        panel, layer, d, t = k = identifier(r)
        s, b, domains = spaces[panel, layer]
        f = profile(r)
        identifier_layout = r[label]
        owner = layouts[identifier_layout]
        require(
            owner.keys() == s.options.keys()
            and all(v in s.options[u] for u, v in owner.items())
            and (not b or owner[b] in domains[d]),
            "invalid witness owner or restricted domain",
        )
        require((k, f) not in verified and f in groups[k], "unexpected witness")
        verified.add((k, f))
        used.add(identifier_layout)
        if obs is not None:
            context = panel, layer, t
            if context not in cache_inputs:
                fixed, packets, _ = buckets(s, obs[t])
                cache_inputs[context] = fixed, packets
                if b:
                    require(
                        not set(s.blocks[b]).intersection(obs[t]),
                        "changed block has an observation",
                    )
            if (context, identifier_layout) not in scores:
                scores[context, identifier_layout] = evaluate(s, *cache_inputs[context], owner)
            require(scores[context, identifier_layout] == f, "witness fixed-tree optimum differs")
    require(
        used == layouts.keys() and len(verified) == sum(map(len, groups.values())),
        "missing witness",
    )
    return len(verified)


def run(chen=None):
    spaces = {k: (s, b, d) for k, s, b, d in cases()}
    observed = labels(STUDY, chen) if chen is not None else None
    groups = defaultdict(Counter)
    for r in read(HERE, "frontiers"):
        k = identifier(r)
        require(profile(r) not in groups[k] and int(r["placements"]) > 0, "duplicate frontier")
        groups[k][profile(r)] = int(r["placements"])
    expected = {(p, l, s, t) for (p, l), (_, _, d) in spaces.items() for s in d for t in TREATMENTS}
    require(groups.keys() == expected, "domain coverage")
    result = {
        a: equal(a, b)
        for a, b in (
            ("frontiers", "frontiers"),
            ("discrete", "spectrum"),
            ("intervals", "intervals"),
        )
    }
    result["witnesses"] = [examples(f, spaces, groups, observed) for f in (HERE, MAIN)]
    result["slices"] = compare_curves(groups)
    print(
        "Checked fixed-tree histories with observations."
        if observed is not None
        else "Compared stored distributions and layouts only. No character data read."
    )
    print(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path)
    run(**vars(parser.parse_args()))
