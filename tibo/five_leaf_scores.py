"""G43. Paired and conditional readouts with one vote per measured locus."""

import argparse
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .five_leaf_counts import (
    COUNTS,
    HOME,
    KEYS,
    MATRIX,
    METRIC,
    NODES,
    PANELS,
    PRIMARY,
    STUDY,
    TIPS,
    Conflicts,
    marginal,
    validate,
)
from .five_leaf_theory import ALPHABET, THEORY, TRIPLES, check_witness
from .optional_scores import HALVES, classify
from .registry import verify_files
from .systematics import dump, ensure, rows, tsv

RESULTS = HOME / "results"
WINDOWS = ("native", "paired", "balanced", "base_A")
REVERSE = ("B", "C")
SOURCE_FILES = (
    "theory.tsv",
    "summary.json",
    "units.tsv.gz",
    "joint.tsv.gz",
    "patterns.tsv.gz",
    "witnesses.tsv.gz",
    "margins.tsv.gz",
)
PROFILE_KEYS = ("n", "vote", "n_even", "even", "n_odd", "odd")
BASES = ("all", *ALPHABET)


def data(design, *, read=None):
    """Check all sparse patterns against theory, witnesses, dense counts and margins."""
    if read is None:
        verify_files(COUNTS, SOURCE_FILES)
        ensure((COUNTS / "theory.tsv").read_text() == tsv(THEORY.values()), "theory changed")

    def table(name):
        if read is not None:
            return read("g43.counts." + name)
        return rows(COUNTS / (name + ".tsv.gz"))

    ensure(
        list(table("units")) == [{k: str(v) for k, v in r.items()} for r in design.units()],
        "different five-leaf registration",
    )
    patterns = defaultdict(dict)
    for a, b in zip(table("patterns"), table("witnesses"), strict=True):
        ensure(all(b[k] == v for k, v in a.items()), "witness order or count")
        p, n, u, i = (a[k] for k in KEYS)
        word = a["pattern"]
        tips = tuple(int(b[k]) for k in TIPS)
        check_witness(word, tips, tuple(int(b[k]) for k in METRIC))
        ensure(
            tips[2] == design.cases[n, u]["tip"]
            and all(
                t in arm
                for t, arm in zip((tips[0], tips[1], *tips[3:]), design.arms[n], strict=True)
            ),
            "witness leaf set",
        )
        current = patterns[p, n, u, int(i)]
        ensure(
            word not in current and design.loci[int(i)] == b["locus"],
            "duplicate or misplaced pattern",
        )
        current[word] = int(a["count"])
    order = (
        (p, n, u, i, g) for p in PANELS for n, u in design.cases for i, g in enumerate(design.loci)
    )
    groups = defaultdict(list)
    for a, b, (p, n, u, i, g) in zip(table("margins"), table("joint"), order, strict=True):
        ensure(
            all(
                a[k] == b[k] == v
                for k, v in zip((*KEYS, "locus"), (p, n, u, str(i), g), strict=True)
            ),
            "unexpected position",
        )
        cell = tuple(int(a[k]) for k in MATRIX)
        current = patterns.pop((p, n, u, i), {})
        validate(cell, current)
        dense = Counter()
        for word, count in current.items():
            dense[word[:3]] += count
        ensure(
            int(b["n"]) == sum(current.values())
            and int(b["measured"]) == bool(current)
            and all(int(b[k]) == dense[k] for k in TRIPLES),
            "wrong dense joint",
        )
        groups[p, n, u].append((i, g, cell, current))
    ensure(not patterns, "orphan five-leaf counts")
    return groups


def old_profiles(design):
    """Match full and half-panel judgments under original O and I coverage."""
    result = {}
    for home in ("g40", "g41"):
        path = source(STUDY / home / "scores", "profiles.tsv.gz")
        with gzip.open(path, "rt", encoding="utf-8") as f:
            header = next(f).rstrip().split("\t")
            ensure(
                header
                == [
                    "node",
                    "panel",
                    "question",
                    "unit",
                    "record",
                    "tip",
                    "n",
                    "vote",
                    "n0",
                    "half0",
                    "n1",
                    "half1",
                ],
                "old score schema",
            )
            for line in f:
                if not line.startswith(NODES):
                    continue
                n, p, q, u, record, tip, *grades = line.rstrip("\n").split("\t")
                if p not in PANELS or (n, u) not in design.cases:
                    continue
                meta = design.cases[n, u]
                key = p, n, u, q
                ensure(
                    (home == "g40") == (p == PRIMARY)
                    and q in ("O", "I")
                    and key not in result
                    and (record, int(tip)) == (meta["record"], meta["tip"]),
                    "profile identity",
                )
                result[key] = grades
    ensure(len(result) == 2 * len(design.cases) * len(PANELS), "profile completeness")
    return result


def projection(words, index):
    counts = Counter()
    for pattern, n in words.items():
        counts[pattern[index]] += n
    return tuple(counts[d] for d in ALPHABET)


def mix(x, y, l, r):
    return tuple(l * a + r * b for a, b in zip(x, y, strict=True))


def project(words, l, r):
    """Mix the L and R views after restriction. Keep U in each denominator."""
    ol, orr, inner = [projection(words, i) for i in range(3)]
    outer = mix(ol, orr, l, r)
    # A tuple reversing I and either O must also reverse LR|CD. This bound
    # applies separately to every pair of directions in {B,C} x {B,C}.
    rival = sum(n for word, n in words.items() if word[4] in REVERSE)
    ensure(
        max(outer[1:3]) + (l + r) * max(inner[1:3]) <= (l + r) * (sum(inner) + rival),
        "impossible joint excess",
    )
    return outer, inner


def windows(cell, words):
    native = marginal(cell)
    outer, inner = native["O"][4:], native["I"][4:]
    ensure(bool(sum(outer) and sum(inner)) == bool(words), "inconsistent paired coverage")
    yield "native", outer, inner
    if not words:
        for window in WINDOWS[1:]:
            yield window, (0,) * 4, (0,) * 4
        return
    l, r = cell[:2]
    a, b = project(words, l, r)
    ensure(
        all(x * l * r == y for x, y in zip(outer, a, strict=True))
        and all(x * cell[4] == y for x, y in zip(inner, b, strict=True)),
        "joint mixing changed ratios",
    )
    yield "paired", outer, inner
    yield "balanced", *project(words, 1, 1)
    restricted = {w: v for w, v in words.items() if w[4] == "A"}
    yield "base_A", *project(restricted, l, r)


def sign(votes):
    """Single-locus descriptive majority. Not a leave-one-out judgment."""
    den = sum(votes)
    if not den:
        return "missing"
    return next((d for d, n in zip(ALPHABET[:3], votes[:3], strict=True) if 2 * n > den), "mixed")


def features(pattern):
    l, r, i = pattern[:3]
    matched = l in REVERSE and l == r
    opposed = l in REVERSE and r in REVERSE and l != r
    one = (l in REVERSE) != (r in REVERSE)
    inner = i in REVERSE
    return {
        "same_O": matched,
        "different_O": opposed,
        "one_O": one,
        "I": inner,
        "same_O_I": matched and inner,
        "different_O_I": opposed and inner,
        "one_O_I": one and inner,
    }


EVENTS = {p: features(p) for p in THEORY}
EVENT_KEYS = tuple(next(iter(EVENTS.values())))


def decimal(fraction):
    return format(float(fraction), ".15g")


def by_base(entries):
    """Tuple totals plus separate per-locus shares conditional on the base state."""
    for base in BASES:
        n = total = 0
        counts, support, probabilities = Counter(), Counter(), Counter()
        for _, _, _, words in entries:
            selected = {p: v for p, v in words.items() if base == "all" or base == p[4]}
            den = sum(selected.values())
            if not den:
                continue
            n += 1
            total += den
            for k in EVENT_KEYS:
                num = sum(v for p, v in selected.items() if EVENTS[p][k])
                counts[k] += num
                support[k] += int(num > 0)
                probabilities[k] += Fraction(num, den)
        result = {"base": base, "loci": n, "tuples": total}
        for k in EVENT_KEYS:
            result["tuples_" + k] = counts[k]
            result["loci_" + k] = support[k]
            result["mean_" + k] = decimal(probabilities[k] / n) if n else ""
        yield result


def per_site(key, entries):
    series = defaultdict(list)
    sites = []
    for position, gene, cell, words in entries:
        base_n = sum(v for p, v in words.items() if p[4] == "A")
        for window, outer, inner in windows(cell, words):
            site = {
                **key,
                "window": window,
                "position": position,
                "locus": gene,
                "joint": sum(words.values()),
                "base_A": base_n,
            }
            for q, votes in (("O", outer), ("I", inner)):
                if sum(votes):
                    series[window, q].append((position, gene, votes))
                site[q] = sign(votes)
                for d, count in zip(ALPHABET, votes, strict=True):
                    site[q + "_" + d] = count
            sites.append(site)
    return series, sites


def unpaired(series):
    """Describe the contribution lost by requiring both questions to be measurable."""
    for q in ("O", "I"):
        common = {i for i, _, _ in series["paired", q]}
        separate = [r for r in series["native", q] if r[0] not in common]
        _, details = classify(separate)
        for section, stats in zip(HALVES, details, strict=True):
            yield {"question": q, "subset": section, **stats}


def compare(key, sites, grades):
    """Separate a double reversal in a single locus from aggregate screen directions."""
    paired = [s for s in sites if "missing" not in (s["O"], s["I"])]
    o, i = (grades[q]["unanimous"] for q in ("O", "I"))
    both = o in REVERSE and i in REVERSE
    overlap = Counter((s["O"], s["I"]) for s in paired)
    double = sum(overlap[x, y] for x in REVERSE for y in REVERSE)
    n = len(paired)
    result = {
        **key,
        "n_O": grades["O"]["n"],
        "n_I": grades["I"]["n"],
        "paired": n,
        "O_only": grades["O"]["n"] - n,
        "I_only": grades["I"]["n"] - n,
        "neither": sum(s["O"] == s["I"] == "missing" for s in sites),
        "O": o,
        "I": i,
        "both_robust": int(both),
        "O_reverse": sum(s["O"] in REVERSE for s in paired),
        "I_reverse": sum(s["I"] in REVERSE for s in paired),
        "both_reverse": double,
        **{x + y: overlap[x, y] for x in REVERSE for y in REVERSE},
        "both_match": overlap[o, i] if both else "",
    }
    ensure(
        result["O_only"] + result["I_only"] + n + result["neither"] == len(sites), "site partition"
    )
    if key["window"] == "base_A":
        ensure(not both and not double, "incompatible conditional reversal")
    return result


def blocks(outcomes):
    grouped = defaultdict(list)
    for r in outcomes:
        grouped[r["panel"], r["node"], r["block"], r["window"]].append(r)
    for (p, n, b, w), sub in grouped.items():
        a, d = ({r["record"] for r in sub if r[q] in REVERSE} for q in ("O", "I"))
        yield {
            "panel": p,
            "node": n,
            "block": b,
            "window": w,
            "units": len(sub),
            "exclude": ",".join(sorted(a)),
            "include": ",".join(sorted(d)),
            "conflict": int(bool(a and d)),
            "same_e": ",".join(sorted(a & d)),
        }


def calculate(design, old, groups):
    """From verified five-leaf cells and prior panel votes to all result tables."""
    old = dict(old)
    details, profiles, base, observed, subset, sites = [], [], [], [], [], []
    separate = []
    for (p, n, u), entries in groups.items():
        meta = design.cases[n, u]
        key = {"panel": p, "node": n, "unit": u, **meta}
        series, table = per_site(key, entries)
        sites.extend(table)
        separate.extend({**key, **row} for row in unpaired(series))
        for row in by_base(entries):
            base.append({**key, **row})
        for word in THEORY:
            counts = [m.get(word, 0) for _, _, _, m in entries]
            observed.append(
                {**key, "pattern": word, "loci": sum(v > 0 for v in counts), "tuples": sum(counts)}
            )
        for window in WINDOWS:
            grades = {}
            idw = {**key, "window": window}
            for q in ("O", "I"):
                summary, children = classify(series[window, q])
                grades[q] = summary
                profiles.append({**idw, "question": q, **summary})
                if window == "native":
                    ensure(
                        old.pop((p, n, u, q)) == [str(summary[k]) for k in PROFILE_KEYS],
                        "G40/G41 original vote differs",
                    )
                for section, stats in zip(HALVES, children, strict=True):
                    details.append({**idw, "question": q, "subset": section, **stats})
            sub = [s for s in table if s["window"] == window]
            subset.append(compare(idw, sub, grades))
    ensure(not old, "old votes unused")
    decisions = list(blocks(subset))
    ensure(
        all(d["conflict"] for d in decisions if d["panel"] == PRIMARY and d["window"] == "native"),
        "missing G40 conflict",
    )
    summary = {
        "checked_profiles": len(profiles) // len(WINDOWS),
        "locus_rows": len(sites),
        "grades": len(profiles),
        "subsets": len(details),
        "blocks": len(decisions),
        "theory": len(THEORY),
        "by_panel": {},
    }
    for p in PANELS:
        summary["by_panel"][p] = {
            w: {
                "both_blocks": sum(
                    d["conflict"] for d in decisions if d["panel"] == p and d["window"] == w
                ),
                "both_units": sum(
                    r["both_robust"] for r in subset if r["panel"] == p and r["window"] == w
                ),
            }
            for w in WINDOWS
        }
    return {
        "sites": sites,
        "unpaired": separate,
        "profiles": profiles,
        "evidence": details,
        "strata": base,
        "observed": observed,
        "units.tsv": tsv(subset),
        "blocks.tsv": tsv(decisions),
        "summary.json": dump(summary),
    }


def run(out=None):
    design = Conflicts()
    products = calculate(design, old_profiles(design), data(design))
    return deliver(out or RESULTS, products, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
