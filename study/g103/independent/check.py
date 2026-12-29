"""G103. Pin six owners in G40 and count the remaining assignments."""

from collections import Counter, defaultdict
from math import prod
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read
from study.g97.independent.check import components, tally

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "g103/results"


def owners(frame, state, b):
    fixed = {n for n in frame.targets if b in state.lower[n]}
    free = {n for n in frame.targets if b in state.upper[n] - state.lower[n]}
    (deepest,) = fixed - {frame.parent[n] for n in fixed}
    return free | {deepest}


def remaining(frame, state):
    free = defaultdict(set)
    touch = defaultdict(set)
    before = defaultdict(set)
    after = defaultdict(set)
    for n, t in frame.targets.items():
        choices = state.upper[n] - state.lower[n]
        for b in choices:
            free[b].add(n)
        bands = [choices & set(g) for _, g in t.bands if not choices.isdisjoint(g)]
        for i in range(1, len(bands)):
            for b in choices:
                touch[b].add((n, i))
                (before if any(b in g for g in bands[:i]) else after)[b].add((n, i))
    opts = defaultdict(Counter)
    for b, nodes in free.items():
        for leaf in nodes | {None}:
            chain = set()
            while leaf in nodes:
                chain.add(leaf)
                leaf = frame.parent[leaf]
            opts[b][
                frozenset(g for g in after[b] if g[0] in chain),
                frozenset(g for g in before[b] if g[0] not in chain),
            ] += 1
    return prod(
        tally(bs, touch, opts) for bs in components({b: touch[b] for b in free})
    )


def main():
    assert __debug__
    u = Universe(ROOT)
    w, _ = baseline(u, "working")
    frame = w.frame
    shared = {
        tuple(r["term"].split("/"))
        for r in read(ROOT / "g88/results/sources.tsv.gz")
        if r["conflict"] == "0"
    }
    common = frame.solve(shared)
    assert not common.conflicts
    units = list(read(HERE / "units.tsv"))
    assert {
        (r["block"], r["unit"], tuple(sorted(r["records"].split(",")))) for r in units
    } == {
        (b, k, tuple(sorted(u.records[k])))
        for b in {r["block"] for r in units}
        for k in u.blocks[b]
    }
    pos = list(read(HERE / "positions.tsv.gz"))
    factors = list(read(HERE / "factors.tsv"))
    blocks = {r["block"] for r in factors}
    (special,) = {r["block"] for r in factors if int(r["includes_rest"])}
    for b in blocks:
        assert owners(frame, common, b) == {r["owner"] for r in pos if r["block"] == b}
    for r in factors:
        b = r["block"]
        state = frame.solve(
            shared | {tuple(t.split("/")) for t in r["retained"].split(",")}
        )
        assert not state.conflicts
        domain = owners(frame, state, b)
        assert domain == {
            v["owner"] for v in pos if v["block"] == b and v["choice"] == r["choice"]
        }
        assert len(domain) == int(r["positions"])
    (dual,) = {r["block"] for r in factors if r["indices"] == "5,6"}
    assert frame.solve(
        shared | {(n, dual, "in") for n in ("i10-n08258", "i10-n08415")}
    ).conflicts
    guards = {r["node"]: r["early"] for r in read(HERE / "guards.tsv")}
    for n, b in guards.items():
        bands = [
            set(items) & (common.upper[n] - common.lower[n])
            for _, items in frame.targets[n].bands
        ]
        first, late = [g for g in bands if g]
        assert first == {b} and len(late) == 28 and len(late & blocks) == 5
    total = {}
    for r in read(HERE / "other.tsv"):
        gate = r["requires"]
        pins = set()
        for b in blocks:
            o = (
                gate
                if gate and b == special
                else min(
                    v["owner"]
                    for v in pos
                    if v["block"] == b and v["choice"] == ("OO" if b == dual else "I")
                )
            )
            path = set()
            while o:
                path.add(o)
                o = frame.parent[o]
            pins.update(
                (n, b, "in" if n in path else "out")
                for n in frame.targets
                if b in common.upper[n] - common.lower[n]
            )
        state = frame.solve(shared | pins)
        assert not state.conflicts
        assert {n for n, b in guards.items() if b in state.lower[n]} == set(
            filter(None, [gate])
        )
        total[gate] = remaining(frame, state)
        assert total[gate] == int(r["assignments"])
    for r in factors:
        terms = [
            v for v in pos if v["block"] == r["block"] and v["choice"] == r["choice"]
        ]
        assert int(r["factor"]) == sum(
            total[v["requires"]] if v["block"] == special else 1 for v in terms
        )
    for p in read(ROOT / "g100/results/plans.tsv"):
        selected = [
            int(r["factor"])
            for r in factors
            if "".join(p["choices"][int(i)] for i in r["indices"].split(","))
            == r["choice"]
        ]
        assert len(selected) == 6 and prod(selected) == int(p["assignments"])
    print(
        "Verified G40 position domains, incompatibility, pinned counts and all products."
    )


if __name__ == "__main__":
    main()
