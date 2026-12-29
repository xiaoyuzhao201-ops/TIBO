"""Check G94 from ordered target stages and parent requirements in the G40 audit."""

from collections import Counter, defaultdict
from pathlib import Path

from study.g40.constraints.audit import Universe, baseline
from study.g40.constraints.history import read

ROOT = Path(__file__).resolve().parents[2]
G88 = ROOT / "g88/results"
G91 = ROOT / "g91/results"
DIR = ROOT / "g94/results"


def main():
    assert __debug__
    u = Universe(ROOT)
    whole, _ = baseline(u, "working")
    frame = whole.frame
    terms = {r["term"] for r in read(G88 / "sources.tsv.gz")}
    models = {}
    for r in read(G88 / "options.tsv.gz"):
        if r["least"] == "1" and r["kind"] in ("record", "demand"):
            keep = terms - set(r["dropped"].split(","))
            state = frame.solve({tuple(v.split("/")) for v in keep})
            assert not state.conflicts
            models[r["kind"]] = state

    def optional(s):
        return {(n, b) for n in frame.targets for b in s.upper[n] - s.lower[n]}

    base = models["record"]
    free = optional(base)
    old = optional(models["demand"])
    scope = free - old
    assert old <= free
    openings = defaultdict(set)
    for n, b in scope:
        openings[b].add(n)
    needed = {}
    children = defaultdict(lambda: defaultdict(set))
    inverse = defaultdict(set)
    for key in free:
        pending = [key]
        additions = set()
        while pending:
            n, b = pending.pop()
            if (n, b) in additions or b in base.lower[n]:
                continue
            assert (n, b) in free
            additions.add((n, b))
            p = frame.parent[n]
            if p:
                pending.append((p, b))
            for _, band in frame.targets[n].bands:
                if b in band:
                    break
                pending.extend((n, c) for c in band if c not in base.lower[n])
        needed[key] = additions
        for n, b in additions:
            inverse[n, b].add(key)
            children[frame.parent[n], b][n].add(key)
    relations = defaultdict(lambda: defaultdict(set))
    for r in read(DIR / "boundary.tsv.gz"):
        relations[r["node"], r["block"]][r["relation"]].add(
            (r["other_node"], r["other_block"])
        )
    selected = {(r["block"], r["deepest"]): r for r in read(DIR / "patterns.tsv.gz")}
    nodes = sorted({r["node"] for r in read(G91 / "nodes.tsv")})
    choices = {r["block"] for r in read(G91 / "patterns.tsv")}
    ids = {(r["block"], r["bits"]): r["option"] for r in read(G91 / "patterns.tsv")}
    multiplicities = Counter({1: 1})
    for info in read(DIR / "blocks.tsv"):
        b = info["block"]
        shadows = Counter()
        implications = exclusive = 0
        for n in openings[b] | {""}:
            k = n, b
            path = set()
            parent = n
            while parent:
                if parent in openings[b]:
                    path.add((parent, b))
                parent = frame.parent[parent]
            extras = needed.get(k, set())
            assert path == extras & scope
            if n:
                cannot = set()
                for h, v in extras:
                    for other, which in children[frame.parent[h], v].items():
                        if other != h:
                            cannot.update(which)
                assert cannot & scope == {
                    (a, b)
                    for a in openings[b]
                    if (a, b) not in path and k not in needed[a, b]
                }
                assert relations[k]["exclusive"] == cannot & old
                assert relations[k]["requires"] == extras & old
                assert relations[k]["required_by"] == inverse[k] & old
                implications += len(path) - 1
                exclusive += len(cannot & scope)
            shadow = "".join(str(int((z, b) in path)) for z in nodes)
            shadows[shadow] += 1
            candidate = selected.pop((b, n))
            assert candidate["selected"] == ",".join(sorted(z for z, _ in path))
            assert int(candidate["outside"]) == len(extras & old)
            assert candidate["option"] == (ids[b, shadow] if b in choices else "")
        assert implications == int(info["implications"]) and exclusive == 2 * int(
            info["exclusive"]
        )
        assert len(shadows) == (28 if b in choices else 1)
        following = Counter()
        for count, m in multiplicities.items():
            for s, n in Counter(shadows.values()).items():
                following[s * count] += m * n
        multiplicities = following
    assert not selected
    assert multiplicities == {
        int(r["extensions"]): int(r["configurations"])
        for r in read(DIR / "histogram.tsv")
    }
    (summary,) = read(DIR / "summary.tsv")
    assert sum(k * v for k, v in multiplicities.items()) == int(summary["joint"])
    assert sum(multiplicities.values()) == int(summary["projected"])
    # A non-extreme witness. Four other newly freed blocks are not selected here.
    n = "i10-n34119"
    first = (n, "b2e10813dc4f2518755a0")
    prerequisite = (n, "b59c12082da897e5cd845")
    assert prerequisite in old and first in scope and prerequisite in needed[first]
    positive = frame.solve(base.active | {(*first, "in")})
    assert not positive.conflicts and prerequisite[1] in positive.lower[n]
    impossible = frame.solve(base.active | {(*first, "in"), (*prerequisite, "out")})
    assert impossible.conflicts
    print(
        len(scope),
        "variables,",
        sum(len(a) for x in relations.values() for a in x.values()),
        "external pairs,",
        len(multiplicities),
        "extension counts verified",
    )


if __name__ == "__main__":
    main()
