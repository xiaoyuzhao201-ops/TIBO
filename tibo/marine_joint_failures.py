"""G110. Synchronized support on the same refinements, plus a two-clade tree census."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

from .marine_donor_rates import (
    BLOCK,
    CHOICES,
    NODE,
    PARENT,
    ROOT,
    ensure,
    load,
    recodings,
    reload_domains,
)
from .resolution_count import resolutions
from .resolution_domains import setup
from .resolution_unique import local_choices, numeric
from .systematics import rows, tsv

HOME = ROOT / "study/g110"
RATES = ((3, 1), (3, 1), (5, 2))
EMPTY = ((0, 1, 1),) * 3


def convolve(a, b):
    # Bits 0,1,2 and >=3. Saturating counts above 2 preserves the query exactly.
    values = 0
    for k in range(4):
        if a & (1 << k):
            values |= b << k
    return (values & 7) | (8 if values >= 8 else 0)


def project(x, y, u, v, external):
    gain, loss = u, v
    delta = x[0] + y[0]
    low = convolve(x[1], y[1])
    high = convolve(x[2], y[2])
    if not external:
        return delta, low, high
    left = (low if delta + gain >= 0 else 0) | (convolve(high, 2) if delta + gain <= 0 else 0)
    right = (low if loss <= delta else 0) | (high if delta <= loss else 0)
    return min(delta, loss) - min(0, delta + gain), left, right


@lru_cache(40000)
def combine(a, b, external):
    return tuple(project(x, y, g, l, external) for x, y, (g, l) in zip(a, b, RATES, strict=True))


def leaf(u, states):
    return tuple(
        (0, 1, 1) if u not in s else (-g, 2, 1) if s[u] else (l, 1, 1)
        for (g, l), s in zip(RATES, states, strict=True)
    )


@lru_cache(65536)
def refine(family, external):
    if len(family) == 1:
        return frozenset(family)
    if external and EMPTY in family:
        nonempty = tuple(v for v in family if v != EMPTY)
        return refine(nonempty or (EMPTY,), True)
    if not external and family.count(EMPTY) > 1:
        slim = tuple(sorted((EMPTY,) + tuple(v for v in family if v != EMPTY)))
        if len(slim) == 1:
            return frozenset([EMPTY])
        return refine(slim, False)
    items, counts = zip(*Counter(family).items(), strict=True)
    result = set()
    for k in product(*(range(n + 1) for n in counts)):
        if not any(k):
            continue
        rest = tuple(n - j for n, j in zip(counts, k, strict=True))
        if k > rest:
            continue

        def side(n):
            return tuple(item for item, c in zip(items, n, strict=True) for _ in range(c))

        for a, b in product(refine(side(k), True), refine(side(rest), True)):
            result.add(combine(a, b, external))
    return frozenset(result)


def support(s, states):
    children, fixed, moving, _ = setup(s, {})
    tree = {}
    for n in reversed(s.parent):
        bag = {(0, tuple(sorted(leaf(u, states) for u in fixed[n])))}
        for c in children[n]:
            child = tree.pop(c)
            bag = {
                (i | j, tuple(sorted((*family, v))))
                for i, family in bag
                for j, v in child
                if not i & j
            }
        for bit, b, index in moving[n]:
            options = set()
            payload = tuple(leaf(u, states) for u in s.blocks[b])
            for m, f in bag:
                if index or m & bit:
                    options.add((m if index else m ^ bit, f))
                if not m & bit:
                    options.add((m | bit if index else m, tuple(sorted(f + payload))))
            bag = options
        if n == s.root:
            ensure(all(not m for m, _ in bag), "pending block")
            return {tuple(v[2] for v in x) for _, f in bag for x in refine(f, False)}
        tree[n] = {(m, x) for m, f in bag for x in refine(f, True)}
        suffix = n.removeprefix("i10-n00")
        check = {
            "081": {(2, 1, 1)},
            "092": {(-5, 2, 1), (-3, 2, 1)},
            "069": {(2, 1, 1)},
            "141": {(2, 2, 2)},
            "236": {(2, 1, 1)},
            "655": {(2, 1, 1)},
        }
        if suffix in check:
            ensure({x[2] for m, x in tree[n]} == check[suffix], n)
    raise ValueError("missing root")


def root_split(known, unknown):
    # One named child (67), all other informative children on the opposite side.
    return sum(
        comb(unknown, j) * resolutions(j + 1) * resolutions(known + unknown - j)
        for j in range(unknown + 1)
    )


def census(s, direct):
    """Scalar count using only the two predicted clades and known-tip presence."""
    kids, units, moving, _ = setup(s, {})
    messages = {b: tuple(int(u in direct) for u in group) for b, group in s.blocks.items()}
    ensure(sorted(kids[s.root]) == ["i10-n00067", "i10-n00236", "i10-n00655"], "root children")
    ensure(sorted(kids[PARENT]) == ["i10-n00081", NODE] and not moving[PARENT], "local children")
    for _, b, _ in moving[s.root]:
        ensure(all(direct.get(u, 0) == 0 for u in s.blocks[b]), "unexpected root positive")
    ensure(len(units["i10-n00078"]) == 1 and direct[units["i10-n00078"][0]] == 0, "78 sibling")
    for x, y in [("067", ["068", "141"]), ("068", ["069", "078"]), ("078", ["080"])]:
        n = "i10-n00" + x
        ensure(
            not moving[n]
            and len(units[n]) == int(x == "078")
            and sorted(kids[n]) == ["i10-n00" + z for z in y],
            n,
        )
    outside = s.options[BLOCK] == CHOICES["outside"]
    ensure(len(units[PARENT]) == 2 * int(outside), "donors")
    carry = {}
    total = isolated = 0
    for node in reversed(s.parent):
        table = Counter({0: 1})
        for c in kids[node]:
            next_table = Counter()
            child = carry.pop(c)
            for i, q in table.items():
                for j, w in child.items():
                    if not i & j:
                        next_table[i | j] += q * w
            table = next_table
        terms = Counter()
        for mask, count in table.items():
            for rest, fixed, options, valid in local_choices(mask, moving[node], messages, None):
                k = len(kids[node]) + len(units[node]) + len(fixed)
                ways = numeric(k, tuple(map(len, options)), valid)
                terms[rest] += count * ways
                if node == s.root:
                    ensure(not options and not rest and not units[node], "root choices")
                    total += count * ways
                    isolated += count * root_split(2 + sum(fixed), len(fixed) - sum(fixed))
        carry[node] = terms
    ensure(not outside or (total % 5 == 0 and isolated % 5 == 0), "local factors")
    return total, isolated


def local_check():
    zero = (2, 1, 1)
    donor = (-5, 2, 1)
    for m in (donor, (-3, 2, 1), (-1, 2, 1)):
        step = project(project(m, zero, 5, 2, True), zero, 5, 2, True)
        branch = project(step, (2, 2, 2), 5, 2, True)
        ensure(branch == ((1, 4, 2) if m == donor else (2, 4, 4)), "67 split")
        ensure(project(branch, zero, 5, 2, True) == (2, 4, 4), "extra zero sister")
    for b in (donor, (-3, 2, 1)):

        def binary(labels):
            if len(labels) == 1:
                yield labels[0][1], False
                return
            for mask in range(2 ** (len(labels) - 1) - 1):
                left = (labels[0],) + tuple(x for j, x in enumerate(labels[1:]) if mask >> j & 1)
                right = tuple(x for x in labels if x not in left)
                for (x, _), (y, _) in product(binary(left), binary(right)):
                    yield project(x, y, 5, 2, True), len(left) == 1

        output = list(binary((("81", zero), ("92", b), ("d1", donor), ("d2", donor))))
        ensure(
            Counter(output) == Counter({(donor, False): 12, ((-3, 2, 1), True): 3}), "local split"
        )


def compute(chen):
    local_check()
    states = [s for label, n, s in recodings(load(ROOT, chen))]
    base = dict(reload_domains())["d4"]
    ledger = []
    counts = {}
    for case, opts in CHOICES.items():
        s = replace(base, options={**base.options, BLOCK: opts})
        profiles = support(s, states)
        ensure(all(len({bool(t & 4) for t in v}) == 1 for v in profiles), "mixed failure")
        if case != "both":
            counts[case] = census(s, states[2])
        ledger.extend(
            {"case": case, "native": x, "no_same_name": y, "direct": z}
            for x, y, z in sorted(profiles)
        )
    total, separate = counts["outside"]
    ensure(total % 5 == separate % 5 == 0, "overlap")
    counts["both"] = tuple(
        a + 4 * b // 5 for a, b in zip(counts["base"], counts["outside"], strict=True)
    )
    results = []
    windows = list(rows(ROOT / "study/g107/results/windows.tsv.gz"))
    for case, (n, k) in counts.items():
        failed = 0 if case == "base" else 4 * separate // 5
        for policy, r in zip(
            ("native", "no_same_name", "direct"),
            (Fraction(3), Fraction(3), Fraction(5, 2)),
            strict=True,
        ):
            (row,) = [
                x
                for x in windows
                if x["policy"] == policy
                and x["case"] == case
                and x["root"] == "1"
                and (
                    x["lo"] == x["hi"] == str(r)
                    or Fraction(x["lo"]) < r
                    and (x["hi"] == "inf" or r < Fraction(x["hi"]))
                )
            ]
            ensure(int(row["trees"]) == n and int(row["allows_2"]) == n - failed, "G107")
        for bits in product("01", repeat=3):
            mask = "".join(bits)
            weight = {"000": n - failed, "111": failed}.get(mask, 0)
            results.append(
                {
                    "case": case,
                    "fail": mask,
                    "count": weight,
                    "total": n,
                    "isolated": k,
                    "share": str(Fraction(weight, n)),
                }
            )
    return {"results.tsv": tsv(results), "support.tsv": tsv(ledger)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chen", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        args.out.mkdir()
    for k, v in compute(args.chen).items():
        if args.out:
            (args.out / k).write_text(v)
        else:
            ensure((HOME / "results" / k).read_text() == v, k)
