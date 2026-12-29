"""G66 cross-check. Use raw G28 bands and sets of witness identities, not G66's solver."""

from collections import defaultdict
from itertools import groupby
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read, verified
from study.g49.independent.merge import votes
from study.g54.independent.delta import Series
from study.g54.independent.merge import original_profiles, registration

STUDY = Path(__file__).resolve().parents[2]
DATA = STUDY / "g66/results"
PANEL = ("z24-loci", "onekp-loci", "chen-loci")


def project(witnesses):
    return tuple(any(p == panel for p, unit in witnesses) for panel in PANEL)


def effects(u):
    refs, extra, paths, _, _ = registration(u)
    blocks = {unit: b for b, units in u.blocks.items() for unit in units}
    original, claims = original_profiles(STUDY, blocks, extra)
    here = STUDY / "g54/scores"
    verified(here, "changes.tsv.gz")
    edits = []
    for a, group in groupby(read(here / "changes.tsv.gz"), key=lambda r: r["anchor"]):
        changed = defaultdict(set)
        for r in group:
            p, n, x, _q = k = tuple(r[z] for z in ("panel", "node", "unit", "question"))
            check(a in refs[p], "not a reference")
            flip = (votes(r)[-1] ^ original[k][-1]) & 3
            if flip:
                check(flip in (1, 2), "invalid action")
                changed[(n, blocks[x]), flip].add((p, x))
        for (pair, bit), flips in changed.items():
            old = claims.get(pair, {}).get(bit, set())
            new = old ^ flips
            if project(new) != project(old):
                edits.append((pair, a, bit, project(old), project(new)))
    return paths, claims, edits


def verify(whole, name, mask, start, edits, positions, old):
    def any_vote(col):
        return any(col[j] and mask & (1 << j) for j in range(3))

    initial = {
        key: sum(b for b, w in start[key].items() if any_vote(w)) for key in start
    }
    moves = defaultdict(set)
    for pair, a, bit, before, after in edits:
        if pair in initial and any_vote(before) != any_vote(after):
            moves[a].add((*pair, "in" if bit == 1 else "out"))
    series = Series(whole, initial, moves, "split")
    selected = lambda row: (row["layer"], int(row["mask"])) == (name, mask)
    by_node = {r["node"]: r for r in read(DATA / "members.tsv.gz") if selected(r)}
    check(set(by_node) == set(old), "missing groups")
    classes = [r for r in read(DATA / "cohorts.tsv.gz") if selected(r)]
    partition = {frozenset(): set(positions.values())}
    for a, values in moves.items():
        partition[frozenset()].remove(a)
        partition.setdefault(frozenset(values), set()).add(a)
    check(len(classes) == len(partition), "incorrect class count")
    lost = defaultdict(int)
    changed = defaultdict(int)
    first = {}
    n_hard = 0
    for i, row in enumerate(classes):
        check(int(row["index"]) == i, "incorrect class order")
        members = {positions[int(n)] for n in row["anchors"].split(",") if n}
        key = frozenset(moves[next(iter(members))]) if i else frozenset()
        anchors = partition.pop(key)
        check(
            len(anchors) == int(row["count"])
            and (members == anchors if i else not members),
            "membership",
        )
        summary, _raw, groups, _ = series.derive(key)
        check(
            summary[:3]
            == tuple(int(row[z]) for z in ("requests", "conflicts", "deferred")),
            "wrong conflicts",
        )
        if not summary[1]:
            n_hard += len(anchors)
        if not i:
            check(
                all(
                    (groups.get(n) == k) == bool(int(by_node[n]["zero_same"]))
                    for n, k in old.items()
                ),
                "zero",
            )
        smallest = min(anchors, default="")
        for n, k in old.items():
            failed = n not in groups
            moved = n in groups and groups[n] != k
            r = by_node[n]
            check(
                k == r["original"]
                and (int(r["loss_mask"], 16) >> i) & 1 == failed
                and (int(r["change_mask"], 16) >> i) & 1 == moved,
                "identity or failure",
            )
            if failed:
                lost[n] += len(anchors)
            if moved:
                changed[n] += len(anchors)
            if (moved or failed) and smallest:
                first[n] = min(smallest, first.get(n, smallest))
    for n, row in by_node.items():
        check(
            int(row["lost"]) == lost[n] and int(row["changed"]) == changed[n], "totals"
        )
        check(first.get(n, "") == row["first"], "witness")
    check(not partition, "missing condition")
    summary = next(r for r in read(DATA / "conditions.tsv") if selected(r))
    check(n_hard == int(summary["hard_feasible"]), "hard feasibility")
    print(name, mask, len(classes), n_hard, flush=True)


def run():
    u = Universe(STUDY)
    paths, claims, edits = effects(u)
    positions = {int(r["position"]): r["anchor"] for r in read(DATA / "anchors.tsv.gz")}
    check(set(positions.values()) == set(paths) and len(positions) == 20475, "anchors")
    for name in ("working", "strict"):
        whole = baseline(u, name)[0]
        start = {
            pair: {
                b: project(w) for b, w in claims.get(pair, {}).items() if b in (1, 2)
            }
            for pair in whole.frame.variables()
        }
        old = {
            r["node"]: r["id"]
            for r in read(STUDY / "g40/results/new.tsv.gz")
            if r["layer"] == name and r["policy"] == "split_deferred"
        }
        for mask in range(8):
            verify(whole, name, mask, start, edits, positions, old)
    print("Rebuilt both layers, 327616 settings including 16 no-withdrawal controls.")


if __name__ == "__main__":
    run()
