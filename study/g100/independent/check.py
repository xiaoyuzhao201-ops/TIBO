"""G100. Recount every plan with stage-prefix inclusion-exclusion."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read
from study.g97.independent.check import components, tally

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "g100/results"
OLD = ROOT / "g88/results"


B = "b49855e3ed099d2c17476"


def count(frame, state, pieces, cache):
    options = defaultdict(Counter)
    domain = defaultdict(set)
    before = defaultdict(set)
    after = defaultdict(set)
    for n, target in frame.targets.items():
        choices = state.upper[n] - state.lower[n]
        for b in choices:
            domain[b].add(n)
        pending = set(choices)
        j = 0
        for _, items in target.bands:
            if pending.isdisjoint(items):
                continue
            pending -= set(items)
            if not pending:
                break
            j += 1
            for b in choices:
                (after if b in pending else before)[b].add((n, j))
    touch = {b: before[b] | after[b] for b in domain}
    assert not touch[B]
    total = 1
    for bs in components(touch):
        b0 = min(bs)
        if not touch[b0]:
            assert len(bs) == 1
            total *= len(domain[b0]) + 1
            continue
        for b in bs:
            for node in domain[b] | {None}:
                path = set()
                while node in domain[b]:
                    path.add(node)
                    node = frame.parent[node]
                options[b][
                    frozenset(v for v in after[b] if v[0] in path),
                    frozenset(v for v in before[b] if v[0] not in path),
                ] += 1
        signature = frozenset((b, frozenset(options[b].items())) for b in bs)
        if signature not in cache:
            cache[signature] = tally(bs, touch, options)
        value = cache[signature]
        assert pieces.pop(b0) == value
        total *= value
    assert not pieces
    return total


def main():
    assert __debug__
    u = Universe(ROOT)
    whole, _ = baseline(u, "working")
    frame = whole.frame
    terms = {tuple(r["term"].split("/")) for r in read(OLD / "sources.tsv.gz")}
    graph = set(frame.solve(terms).conflicts)
    entries = {r["plan"]: r for r in read(HERE / "plans.tsv")}
    pieces = defaultdict(dict)
    for r in read(HERE / "components.tsv.gz"):
        pieces[r["plan"]][r["first"]] = int(r["assignments"])
    dual = sorted({a[:2] for a, b in graph if a[:2] == b[:2]})
    positions = {
        r["domain"]: set(r["owners"].split(","))
        for r in read(ROOT / "g48/domains/domains.tsv.gz")
        if r["block"] == B and r["panel"] == "g40" and r["layer"] == "working"
    }
    owners = {
        "I": positions["f44-d6c05c56362e3a25a240"],
        "O": positions["f44-6303fd90b2102aaba309"],
    }
    assert len(owners["I"]) == 9 and len(owners["O"]) == 5
    rest = {}
    rejected = {}
    cache = {}
    for r in read(OLD / "options.tsv.gz"):
        if r["kind"] != "demand":
            continue
        i = r["plan"]
        if int(i) % 10 == 0:
            print("plan", i, flush=True)
        rejected[i] = cut = {tuple(s.split("/")) for s in r["dropped"].split(",")}
        assert all(
            any(t in pair and len(cut & set(pair)) == 1 for pair in graph) for t in cut
        )
        state = frame.solve(terms - cut)
        assert not state.conflicts
        item = entries[i]
        assert item["cost"] == r["cost"] and r["six"] == item["six"]
        assert item["choices"] == "".join(
            "I" if b in state.lower[n] else "O" if b not in state.upper[n] else "?"
            for n, b in dual
        )
        forced = {n for n in frame.targets if B in state.lower[n]}
        deepest = forced - {frame.parent[n] for n in forced if n in frame.parent}
        assert len(deepest) == 1
        free = {n for n in frame.targets if B in state.upper[n] - state.lower[n]}
        assert deepest | free == owners[item["choices"][0]]
        digest = sha256()
        for n in sorted(frame.targets):
            for values in (state.lower[n], state.upper[n]):
                digest.update((",".join(sorted(values - {B})) + "\n").encode())
        rest[i] = digest.digest()
        total = count(frame, state, pieces.pop(i), cache)
        assert total == int(item["assignments"])
        assert int(item["rank"]) == 1 + sum(
            int(a["assignments"]) > total for a in entries.values()
        )
    assert not pieces
    pairs = {frozenset(p) for p in combinations(entries, 2)}
    for r in read(HERE / "separation.tsv.gz"):
        x, y = r["plan"], r["other"]
        pairs.remove(frozenset((x, y)))
        a, b = (tuple(r[k].split("/")) for k in ("first", "second"))
        assert (a, b) in graph or (b, a) in graph
        assert (rejected[x] & rejected[y]).isdisjoint((a, b))
    assert not pairs
    for r in read(HERE / "summary.tsv"):
        family = [
            a
            for a in entries.values()
            if r["family"] == "pooled" or bool(a["six"]) == (r["family"] == "each")
        ]
        assert len(family) == int(r["plans"])
        assert sum(int(a["assignments"]) for a in family) == int(r["assignments"])
    for r in read(HERE / "effects.tsv"):
        family = [
            a
            for a in entries.values()
            if (r["family"] == "pooled" or bool(a["six"]) == (r["family"] == "each"))
            and a["choices"][int(r["index"])] == r["choice"]
        ]
        assert set(filter(None, r["plans"].split(","))) == {a["plan"] for a in family}
        assert sum(int(a["assignments"]) for a in family) == int(r["assignments"])
    near = {
        frozenset((a, b))
        for a, b in combinations(entries, 2)
        if sum(
            x != y
            for x, y in zip(entries[a]["choices"], entries[b]["choices"], strict=True)
        )
        == 1
    }
    for r in read(HERE / "comparisons.tsv.gz"):
        near.remove(frozenset((r["plan_in"], r["plan_out"])))
        if r["index"] == "0":
            x, y = r["plan_in"], r["plan_out"]
            assert {b for _, b, _ in rejected[x] ^ rejected[y]} == {B}
            assert rest[x] == rest[y]
            assert 5 * int(r["count_in"]) == 9 * int(r["count_out"])
        for sign in ("in", "out"):
            item = entries[r["plan_" + sign]]
            assert (
                r["count_" + sign] == item["assignments"]
                and r["cost_" + sign] == item["cost"]
            )
            assert item["choices"][int(r["index"])] == sign[0].upper()
    assert not near
    print(len(entries), "plans verified")


if __name__ == "__main__":
    main()
