"""Independent whole-layer count via inclusion-exclusion on filled stage prefixes."""

from collections import Counter, defaultdict
from itertools import product
from math import prod
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read

STUDY = Path(__file__).resolve().parents[2]
HERE = STUDY / "g97/results"
PREV = STUDY / "g88/results"


def components(touches):
    owners = defaultdict(set)
    for b, touched in touches.items():
        for cut in touched:
            owners[cut].add(b)
    rest = set(touches)
    while rest:
        queue = [rest.pop()]
        for block in queue:
            for cut in touches[block]:
                near = rest & owners[cut]
                queue.extend(near)
                rest -= near
        yield frozenset(queue)


def masks(index):
    ordered = list(index)
    for bits in product((0, 1), repeat=len(ordered)):
        yield frozenset(k for k, v in zip(ordered, bits, strict=True) if v)


def local(blocks, touch, options, large):
    cuts = frozenset().union(*(touch[b] for b in blocks))
    assert len(cuts) <= 8
    sizes = Counter()
    for full in masks(cuts):
        # Require all prefixes in full and forbid all later picks after any
        # unfilled prefix. Subtract cases where another prefix is also full.
        ways = 0
        for extra in masks(cuts - full):
            must = full | extra
            count = (-1) ** len(extra)
            for b in blocks:
                count *= sum(
                    w
                    for (active, missing), w in options[b].items()
                    if active <= full and missing.isdisjoint(must)
                )
                if not count:
                    break
            ways += count
        assert ways >= 0
        if ways:
            effect = tuple(
                sum(n for (use, _), n in options[b].items() if use and use <= full)
                for b in large
            )
            sizes[effect] += ways
    return sizes


def tally(bs, touch, options):
    wide = sorted(b for b in bs if len(touch[b]) > 4)
    for b in wide:
        assert all(len(use) <= 1 and not missing for use, missing in options[b])
    small = {b: touch[b] for b in bs if b not in wide}
    totals = Counter({tuple(options[b][frozenset(), frozenset()] for b in wide): 1})
    for part in components(small):
        freq = local(part, touch, options, wide)
        new = Counter()
        for x, k in totals.items():
            for y, w in freq.items():
                new[tuple(a + b for a, b in zip(x, y, strict=True))] += k * w
        totals = new
    return sum(prod(k) * w for k, w in totals.items())


def calculate(frame, terms, mode, summary):
    state = frame.solve(terms)
    assert not state.conflicts
    early = defaultdict(set)
    late = defaultdict(set)
    choices = defaultdict(set)
    touch = defaultdict(set)
    for n, t in frame.targets.items():
        free = state.upper[n] - state.lower[n]
        for b in free:
            choices[b].add(n)
        parts = [
            free & set(items) for _, items in t.bands if not free.isdisjoint(items)
        ]
        for j in range(1, len(parts)):
            for b in free:
                cut = n, j
                touch[b].add(cut)
                if any(b in band for band in parts[:j]):
                    early[b].add(cut)
                else:
                    late[b].add(cut)
    assert sum(map(len, choices.values())) == int(summary["free"])
    assert prod(len(nodes) + 1 for nodes in choices.values()) == int(
        summary["independent"]
    )
    tracked = (
        {r["block"]: r for r in read(HERE / "dominance.tsv")}
        if mode == "record"
        else {}
    )
    watch = sorted({r["node"] for r in read(STUDY / "g91/results/nodes.tsv")})
    options = defaultdict(Counter)
    locked = defaultdict(Counter)
    for b, nodes in choices.items():
        patterns = Counter()
        for deepest in nodes | {None}:
            current = deepest
            path = set()
            while current and current in nodes:
                path.add(current)
                current = frame.parent[current]
            if current:
                assert b in state.lower[current]
            active = frozenset(t for t in late[b] if t[0] in path)
            missing = frozenset(t for t in early[b] if t[0] not in path)
            options[b][active, missing] += 1
            if b in tracked:
                mark = "".join(str(int(n in path)) for n in watch)
                patterns[mark] += 1
                if mark == tracked[b]["prior"]:
                    locked[b][active, missing] += 1
        if b in tracked:
            ref = tracked[b]
            assert patterns.pop(ref["prior"]) == int(ref["positions"])
            assert max(patterns.values()) == int(ref["strongest_other"])
            assert (
                locked[b][frozenset(), frozenset()]
                == int(ref["neutral"])
                > max(patterns.values())
            )
    groups = {
        frozenset(r["blocks"].split(",")): r
        for r in read(HERE / "components.tsv.gz")
        if r["mode"] == mode
    }
    assert len(groups) == int(summary["components"])
    total = prior = 1
    for bs in components({b: touch[b] for b in choices}):
        ref = groups.pop(bs)
        value = tally(bs, touch, options)
        assert value == int(ref["total"])
        total *= value
        if bs & tracked.keys():
            part = tally(bs, touch, dict(options) | dict(locked))
            assert part == int(ref["prior_projection"])
            prior *= part
        else:
            prior *= value
    assert not groups and total == int(summary["assignments"])
    if tracked:
        assert prior == int(summary["prior_projection"])
    print(mode, len(str(total)), "digits verified", flush=True)


def main():
    assert __debug__
    u = Universe(STUDY)
    whole, _ = baseline(u, "working")
    terms = {r["term"]: r["prior"] == "1" for r in read(PREV / "sources.tsv.gz")}
    sets = {
        r["kind"]: terms.keys() - set(r["dropped"].split(","))
        for r in read(PREV / "options.tsv.gz")
        if r["least"] == "1"
    }
    sets["prior"] = {v for v, kept in terms.items() if kept}
    for row in read(HERE / "summary.tsv"):
        mode = row["mode"]
        calculate(
            whole.frame, {tuple(term.split("/")) for term in sets[mode]}, mode, row
        )


if __name__ == "__main__":
    main()
