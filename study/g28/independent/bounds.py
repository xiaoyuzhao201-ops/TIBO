"""Full-record checks, in the original unmerged record space. Run after common.py."""

import argparse
import csv
import sys
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import chain
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    LEVELS,
    VIEWS,
    Blocks,
    Input,
    Targets,
    bitlist,
    check,
    compute,
    rows,
    signature,
)


def independent_count(low, high, tests):
    # Inclusion-exclusion: E can be above the new group, below it, or equal.
    if low & ~high:
        return 0
    if not tests:
        return 1 << (low ^ high).bit_count()
    includes, within = tests[0]
    rest = tests[1:]
    return (
        independent_count(low, high & within, rest)
        + independent_count(low | includes, high, rest)
        - independent_count(low | includes, high & within, rest)
    )


def intact(group, inp):
    return all(
        sum(len(units[k]) for k in {inp.which[p][r] for r in group}) == len(group)
        for p, units in inp.reg.items()
    )


def compatible(old, candidates):
    # All S tested separately, even when S sets may overlap one another.
    # Sweep old edges by size. Every smaller intersected old edge must be
    # taken in full. Every larger old edge must contain all or none of S.
    old = sorted(old, key=len)
    candidates = sorted(candidates.items(), key=lambda kv: len(kv[1]))
    ok = set()
    head = 0
    sizes = []
    owner = {}
    for key, s in candidates:
        while head < len(old) and len(old[head]) <= len(s):
            sizes.append(len(old[head]))
            for r in old[head]:
                owner[r] = head
            head += 1
        if all(
            x is None or j == sizes[x] for x, j in Counter(map(owner.get, s)).items()
        ):
            ok.add(key)
    owner.clear()
    head = len(old)
    for key, s in reversed(candidates):
        while head and len(old[head - 1]) > len(s):
            head -= 1
            for r in old[head]:
                owner[r] = head
        if key in ok and len(set(map(owner.get, s))) > 1:
            ok.remove(key)
    return ok


def joint(tree, inp, lower, upper):
    # Traverse in target preorder. All targets beginning at or beyond
    # the end of a target's leaf interval are disjoint to its right.
    keys = sorted(lower, key=lambda k: (tree.order[k][0], -tree.order[k][1]))
    starts = [tree.order[k][0] for k in keys]
    lowhits = defaultdict(int)
    highhits = defaultdict(int)
    for i, k in enumerate(keys):
        p = tree.parents[k]
        while p and p not in lower:
            p = tree.parents[p]
        if p:
            check(
                lower[k] <= lower[p] and upper[k] <= upper[p], ("nested extrema", k, p)
            )
        for r in lower[k] - inp.focal:
            lowhits[r] |= 1 << i
        for r in upper[k] - inp.focal:
            highhits[r] |= 1 << i
    conflicts = 0
    involved = 0
    for i, k in enumerate(keys):
        start = bisect_left(starts, tree.order[k][1])
        opposite = matches = 0
        for r in lower[k] - inp.focal:
            opposite |= highhits[r]
        for r in upper[k] - inp.focal:
            opposite |= lowhits[r]
            matches |= highhits[r]
        check(not opposite >> start, ("minimum overlaps disjoint upper", k))
        right = matches >> start
        if right:
            conflicts += right.bit_count()
            involved |= (right << start) | (1 << i)
    return conflicts, involved.bit_count()


def run(tree, level, inp, b, condition, out):
    lower = {}
    upper = {}
    profiles = Counter()
    candidates = {}

    def observe(k, low, high, tests, count, left, right, widths):
        check(independent_count(low, high, tests) == count, ("inclusion-exclusion", k))
        if not count:
            return
        profiles[widths] += 1
        for blocks, group in ((left, lower), (right, upper)):
            raw = frozenset(chain.from_iterable(b.records[j] for j in bitlist(blocks)))
            key = b.hashed(blocks)
            check(
                intact(raw, inp) and signature("tbc", raw & inp.focal) == k,
                ("identity", k),
            )
            check(
                key not in candidates or raw == candidates[key], ("hash collision", key)
            )
            candidates[key] = group[k] = raw

    results = compute(tree, b, condition, observe)
    path = out / f"all18-{condition}-{level}.tsv.gz"
    for row in rows(path):
        key = row["target"]
        check(
            tuple(map(str, results[key]))
            == tuple(
                row[h] for h in ("node", "status", "ways", "low", "high", "shown")
            ),
            ("mismatch", key),
        )
    checked = set(candidates)
    active = set(tree.base)
    for k, eq in tree.eq.items():
        active.update(eq)
        if k != tree.root:
            for e in eq:
                group = frozenset(inp.edges[e])
                if intact(group, inp):
                    check(
                        e not in candidates or candidates[e] == group, "old signature"
                    )
                    candidates[e] = group
    if condition == 1:
        for group in tree.bridge.values():
            active.update(e for e, _ in group)
    for source in VIEWS:
        old = [inp.edges[e] for e in active if source in inp.views[e]]
        ok = compatible(old, candidates)
        check(checked <= ok, ("bound rejected", source, len(checked - ok)))
        candidates = {k: candidates[k] for k in ok}
    for k, decision in results.items():
        shown = sum(e in candidates for e in tree.eq.get(k, ()))
        check(decision[5] == shown, ("shown", k))
    pairs, involved = joint(tree, inp, lower, upper)
    widths = max((sum(t) for t in profiles), default=0)
    return [
        level,
        condition,
        len(results),
        len(lower),
        len(checked),
        sum(r[5] for r in results.values()),
        pairs,
        involved,
        len(profiles),
        widths,
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--registry", type=Path, default=Path("study/registry/inputs"))
    args = parser.parse_args()
    inp = Input(args.registry)
    b = Blocks(inp, set(VIEWS))
    with (args.folder / "bounds.tsv").open("w", encoding="ascii", newline="") as f:
        emit = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        emit(
            [
                "level",
                "condition",
                "targets",
                "feasible",
                "distinct_extrema",
                "shown_sets",
                "upper_conflicting_pairs",
                "upper_involved",
                "distinct_width_profiles",
                "max_free_scc",
            ]
        )
        for level in LEVELS:
            tree = Targets(inp, args.results / (level + ".tsv.gz"))
            for c in [2, 1]:
                row = run(tree, level, inp, b, c, args.folder)
                emit(row)
                print(row, flush=True)


if __name__ == "__main__":
    main()
