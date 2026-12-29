"""Independent fixed-rate verification using G62 upward canonical subtraction."""

import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from functools import cache

from tibo.marine_identities import restrict
from tibo.marine_projection import HOME as G65
from tibo.marine_projection import A, B, coding, frame, products
from tibo.placement_dp import combine, terminal, transmit, winners
from tibo.resolution_domains import apply, setup
from tibo.resolution_unique import ZERO, expand, local, local_choices, minimal
from tibo.systematics import ensure, rows


def upper(tips, rules, rates):
    # Enumerate permissible descendant sets before joining their two parts.
    codes = {c: 1 << i for i, c in enumerate(tips)}
    tests = [(codes[a] | codes[b], codes[z]) for a, b, z in rules]
    valid = {
        mask
        for mask in range(1, 1 << len(codes))
        if all(not mask & z or mask & xy in (0, xy) for xy, z in tests)
    }

    @cache
    def solve(m):
        if m.bit_count() == 1:
            return tips[list(tips)[m.bit_length() - 1]]
        d = Counter()
        for left in valid:
            if left & m == left and left < m ^ left and m ^ left in valid:
                for x, n in solve(left):
                    for y, k in solve(m ^ left):
                        d[transmit(combine(x, y), rates)] += n * k
        return tuple(d.items())

    out = solve((1 << len(codes)) - 1)
    solve.cache_clear()
    return out


def lower(rules, rates):
    # Compute full depth histogram; d>=3 can no longer be pooled for unequal costs.
    from study.g65.audit import NEG, clades, generate, shown

    labels = sorted({NEG} | {x for row in rules for x in row})
    freq = Counter()
    for t in generate(labels):
        sets = []
        clades(t, sets)
        if all(shown(row, sets) for row in rules):
            freq[sum(NEG in c for c in sets)] += 1
    for n in range(len(labels), 11):
        new = Counter()
        for d, k in freq.items():
            new[d + 1] += k * (d + 1)
            new[d] += k * (2 * n - 2 - d)
        freq = new
    v = terminal([0], rates)
    pos = terminal([1], rates)
    out = Counter()
    for d in range(1, 11):
        v = transmit(combine(v, pos), rates)
        if freq[d]:
            out[v] += freq[d]
    return tuple(out.items())


def direct(s, obs, groups, states, rules, rates):
    kids, fixed, mobile, _ = setup(s, obs)

    def send(us):
        return tuple(sorted(terminal([obs.get(u)], rates) for u in us))

    bundle = {b: send(us) for b, us in s.blocks.items()}
    carry = {}
    for node in reversed(s.parent):
        bag = {(0, 0, 0, 0, ()): (1, 0)}
        for child in kids[node]:
            bag = apply(bag, carry.pop(child))
        result = Counter()
        if node == A:
            # Remove all descendants as one permanent block. Their multiplicities
            # are restored by a common scalar at the root.
            ensure(all(k[0] == 0 for k in bag) and not mobile[node], "crossing block")
            tips = {c: ((terminal([states[c]], rates), 1),) for c in groups[A] if c != B}
            tips[B] = lower(rules[B], rates)
            for value, n in upper(tips, rules[A], rates):
                result[0, value] += n
        else:
            for (m, offset, shift, h, f), (k, i) in bag.items():
                for mask, required, options, valid in local_choices(m, mobile[node], bundle, None):
                    permanent = tuple(sorted(send(fixed[node]) + required + f + (ZERO,) * h))
                    choices = (
                        local(permanent, rates, True).items()
                        if node == s.root
                        else minimal(permanent, options, valid, rates)
                    )
                    for value, n in choices:
                        result[mask, expand(value, offset, shift)] += n * k
        carry[node] = {k: (n, 0) for k, n in result.items()}
    ensure(all(m == 0 for m, v in result), "incomplete traversal")
    return result


def main():
    (s,) = (s for (p, l, _), _, s, _ in products() if p == "g40" and l == "strict")
    obs = coding(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
    groups, states, _ = frame(obs)
    windows = list(rows(HERE / "results/windows.tsv.gz"))
    count = 0
    for case in ("p21", "li23", "free"):
        rules = restrict([r for r in rows(G65 / "results/triples.tsv") if r["source"] == case])
        grid = set()
        for r in windows:
            if r["case"] != case:
                continue
            a = Fraction(r["lo"])
            b = Fraction(r["hi"]) if r["hi"] != "inf" else a + 2
            grid.add((a + b) / 2)
        for rate in sorted(grid):
            pair = rate.as_integer_ratio()
            result = direct(s, obs, groups, states, rules, pair)
            for root in ("0", "1", "free"):
                (row,) = (
                    r
                    for r in windows
                    if r["case"] == case
                    and r["root"] == root
                    and (
                        r["lo"] == r["hi"] == str(rate)
                        or Fraction(r["lo"]) < rate
                        and (r["hi"] == "inf" or Fraction(r["hi"]) > rate)
                    )
                )
                factor, rem = divmod(int(row["trees"]), sum(result.values()))
                ensure(factor and not rem, "nonuniform completions")
                freq = Counter()
                for (_, msg), n in result.items():
                    _, vec = winners(msg, root, pair)
                    freq[frozenset(g for _, g, _ in vec)] += factor * n
                gains = set.union(*(set(t) for t in freq))
                ensure(
                    (min(gains), max(gains)) == (int(row["min_gain"]), int(row["max_gain"])),
                    "range",
                )
                for i in range(3):
                    ensure(
                        sum(n for t, n in freq.items() if i in t) == int(row[f"allows_{i}"])
                        and freq[frozenset({i})] == int(row[f"only_{i}"]),
                        "different event count",
                    )
                count += 1
        print(case, len(grid), count, flush=True)


if __name__ == "__main__":
    main()
