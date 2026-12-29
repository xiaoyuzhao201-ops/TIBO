"""Independently reconstruct G42 intersections from the G40 upward/downward verifier.

This program uses only the standard library and the independent archived solvers.
It never loads trait values. Run from the checkout root with python -SB.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read
from study.g41.constraints.audit import FOCUS
from study.tel_sensitivity.check import PANELS, STUDY, check_values, choose, index

POLICIES = {"working": "split_deferred", "strict": "split"}


def projection(frame, state):
    check(not state.conflicts, "inconsistent assignment")
    required = state.lower[FOCUS]
    check(required == state.upper[FOCUS], "root was not fixed")
    path = {None: frozenset()}
    inner = []
    for k in frame.order:
        if k == FOCUS:
            path[k] = {k}
        elif frame.parent[k] in path and frame.parent[k] is not None:
            path[k] = path[frame.parent[k]] | {k}
        else:
            continue
        inner.append(k)
        free = state.upper[k] - state.lower[k]
        check(
            state.upper[k] <= required
            and sum(not free.isdisjoint(b) for _, b in frame.targets[k].bands) <= 1,
            "multiple bands would couple placements",
        )
    locations = {}
    for b in required:
        forced = {k for k in inner if b in state.lower[k]}
        allowed = {k for k in inner if b in state.upper[k]}
        options = {k for k in inner if forced <= path[k] <= allowed}
        check(
            options
            and set.union(*(path[k] for k in options)) == allowed
            and set.intersection(*(path[k] for k in options)) == forced,
            "inexact path bounds",
        )
        locations[b] = options
    return locations, set(inner)


def extra(whole, tag, common, lower, original, inner, tables):
    frame = whole.frame
    lo, hi = common.lower[FOCUS], common.upper[FOCUS]
    (block,) = hi - lo
    (unit,) = whole.u.blocks[block]
    scope = common.active | {(FOCUS, b, "in" if b in hi else "out") for b in frame.choices[FOCUS]}
    upper = frame.solve(scope)
    extended, subset = projection(frame, upper)
    where = extended.pop(block)
    check(extended == original and inner == subset, "old domain changed after projection")
    n = prod(map(len, original.values()))
    a = whole.members(FOCUS, lo)
    b = whole.members(FOCUS, hi)
    # Keep *all* exterior variables at their upper-sample least solution.
    outside = {k for k in frame.targets if k not in inner}
    fixed = {
        (k, i, "in" if i in upper.lower[k] else "out") for k in outside for i in frame.choices[k]
    }
    for expected, reference in ((original, lower), (extended | {block: where}, upper)):
        replay = frame.solve(reference.active | fixed)
        check(projection(frame, replay)[0] == expected, "a layout cannot keep the common exterior")
    changes = sorted((k, t) for k in outside for t in upper.lower[k] - lower.lower[k])
    check(
        all(lower.lower[k] <= upper.lower[k] for k in outside),
        "outside switches in reverse direction",
    )
    row = tables["extension"].pop(tag)
    check_values(
        row,
        low=a[0],
        high=b[0],
        low_units=len(a[1]),
        high_units=len(b[1]),
        low_records=a[2],
        high_records=b[2],
        unit=unit,
        block=block,
        owners=len(where),
        low_placements=n,
        high_placements=n * len(where),
        projected=n,
        extensions_each=len(where),
        outside_minimum_same=int(not changes),
        outside_common=1,
        extra_outside_in=",".join(k + "/" + t for k, t in changes),
    )
    for owner in where:
        row = tables["grafts"].pop((*tag, owner))
        count = sum(len(upper.lower[k] - frame.targets[k].low) for k in outside)
        check_values(row, block=block, unit=unit, placements=n, projected=n, external_in=count)


def domains(whole, tag, tables):
    layer, rule = tag
    frame = whole.frame
    result = choose(whole, layer)
    off = {(FOCUS, b, "out") for b in frame.choices[FOCUS]}
    selected = {p: result[p, rule].active for p in PANELS}
    del result
    domain = defaultdict(dict)
    for r in read(STUDY / "g42/independent/structure/blocks.tsv.gz"):
        if r["layer"] == layer:
            domain[r["panel"]][r["block"]] = set(r["locations"].split(","))
    shared = {b: set.intersection(*(v[b] for v in domain.values())) for b in domain["g40"]}
    for b, values in shared.items():
        row = tables["owners"].pop((*tag, b))
        check(
            set(row["joint"].split(",")) == values
            and all(set(row[p].split(",")) == domain[p][b] for p in PANELS),
            "common domain or panel mismatch",
        )
    for mask in range(1, 1 << len(PANELS)):
        panels = [p for j, p in enumerate(PANELS) if mask & (1 << j)]
        active = frozenset().union(*(selected[p] for p in panels))
        lower = frame.solve(active | off)
        actual, inside = projection(frame, lower)
        direct = {b: set.intersection(*(domain[p][b] for p in panels)) for b in shared}
        check(actual == direct, "projection did not commute with intersection")
        n = prod(map(len, actual.values()))
        same = ",".join(p for p in PANELS if domain[p] == actual)
        row = tables["subsets"].pop((*tag, str(mask)))
        check_values(
            row,
            placements=n,
            matches=same,
            all_positions=int(actual == shared),
            requests=len(active),
            panels=",".join(panels),
        )
        if len(panels) == 2:
            a, b = panels
            left, right = (prod(map(len, domain[p].values())) - n for p in panels)
            check_values(
                tables["pairs"].pop((*tag, a, b)),
                intersection=n,
                first_only=left,
                second_only=right,
            )
        if len(panels) == len(PANELS):
            common = frame.solve(active)
            extra(whole, tag, common, lower, actual, inside, tables)
            base = prod(map(len, domain["g40"].values()))
            fixed_in = sum(len(lower.lower[k] - t.low) for k, t in frame.targets.items())
            fixed_out = sum(len(t.high - lower.upper[k]) for k, t in frame.targets.items())
            check_values(
                tables["joint"].pop(tag),
                matches=same,
                placements=n,
                active=len(active),
                off=len(off),
                base=base,
                base_fraction=Fraction(n, base),
                fixed_in=fixed_in,
                fixed_out=fixed_out,
            )
    return domain


def differences(domain, tag, tables):
    """Read the independent per-placement counts. Reconstruct each enclosing total by summation."""
    layer, rule = tag
    sizes = {p: prod(map(len, v.values())) for p, v in domain.items()}
    data = defaultdict(Counter)
    for r in read(STUDY / "g42/independent/results/full.tsv.gz"):
        if r["layer"] == layer:
            k = tuple(r[v] for v in ("treatment", "root", "cost", "score", "optima"))
            data[r["panel"]][k] = int(r["placements"])
    accumulated = Counter()
    prev = 0
    smaller = {}
    for rank, total in enumerate(sorted(set(sizes.values()))):
        same = [p for p in PANELS if sizes[p] == total]
        leader = same[0]
        check(all(domain[p] == domain[leader] for p in same), "equal sizes, different domains")
        region = (*tag, str(rank))
        check_values(
            tables["regions"].pop(region),
            placements=total - prev,
            outer_total=total,
            same=",".join(same),
        )
        larger = domain[leader]
        shifted = sorted(k for k in smaller if larger[k] != smaller[k])
        check(all(smaller[k] < larger[k] for k in shifted), "not nested")
        # Enumerate the new-block choices explicitly, leaving identical factors unexpanded.
        from itertools import product

        common = prod(len(v) for b, v in larger.items() if b not in shifted)
        patterns = Counter()
        for choice in product(*(larger[b] for b in shifted)):
            mask = sum(1 << i for i, b in enumerate(shifted) if choice[i] not in smaller[b])
            if mask or not rank:
                patterns[mask] += common
        for mask, n in patterns.items():
            check_values(tables["patterns"].pop((*region, str(mask))), placements=n)
        totals = Counter()
        classes = Counter()
        for key, n in data[leader].items():
            entry = tables["distribution"].pop((*region, *key))
            delta = int(entry["placements"])
            check_values(
                entry, outer=n, inner=accumulated[key], fraction=Fraction(delta, total - prev)
            )
            check(
                delta > 0 and delta * total == n * (total - prev),
                "non-proportional or negative difference",
            )
            accumulated[key] += delta
            totals[key[:3]] += delta
            classes[key[:3]] += 1
        check(
            all(data[p] == accumulated for p in same) and len(totals) == 72,
            "lost independent outcomes",
        )
        for q, n in totals.items():
            check(n == total - prev, "incomplete histogram")
            check_values(
                tables["comparison"].pop((*region, *q)),
                classes=classes[q],
                placements=n,
                proportional=1,
            )
        prev = total
        smaller = larger


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=STUDY / "tel_positions")
    directory = parser.parse_args().tables
    keys = {
        "joint": "",
        "extension": "",
        "grafts": "node",
        "owners": "block",
        "pairs": "first second",
        "subsets": "mask",
        "regions": "level",
        "patterns": "level mask",
        "comparison": "level treatment root cost",
        "distribution": "level treatment root cost score optima",
    }
    tables = {
        name: index(
            directory
            / (name + (".tsv.gz" if name in ("distribution", "comparison", "owners") else ".tsv")),
            "layer",
            "policy",
            *suffix.split(),
        )
        for name, suffix in keys.items()
    }
    u = Universe(STUDY)
    for tag in POLICIES.items():
        whole, _ = baseline(u, tag[0])
        domain = domains(whole, tag, tables)
        differences(domain, tag, tables)
        print("Verified", *tag, flush=True)
        del whole
    check(not any(tables.values()), "unused tables")
    print(
        "All 126 treatment subsets, 362/363 projections and 360 aggregate distributions verified."
    )


if __name__ == "__main__":
    main()
