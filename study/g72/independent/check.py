"""G72. Rebuild projections from ancestor incidence and solve via signed support deltas."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read, verified
from study.g49.independent.merge import votes
from study.g54.independent.delta import Series
from study.g54.independent.merge import original_profiles, registration
from study.g66.independent.check import PANEL, STUDY, project
from study.g69.independent.check import tables

HERE = STUDY / "g72"
COMPARE = [
    "requests",
    "conflicts",
    "deferred",
    "forced_in",
    "forced_out",
    "open",
    "newly_unique",
    "variables_sha256",
    "new_sha256",
]


def projection(u, directory):
    refs, extra, paths, _, _ = registration(u)
    cover = defaultdict(set)
    for a, ancestors in paths.items():
        for k in ancestors:
            cover[k].add(a)
    selected = {k: v for k, v in cover.items() if 2 <= len(v) <= 8}
    verified(directory, "actions.tsv.gz", "clades.tsv.gz", "changes.tsv.gz")
    plan = {}
    by_panel = defaultdict(set)
    for r in read(directory / "actions.tsv.gz"):
        p = r["panel"]
        key = p, r["action"]
        members = frozenset(filter(None, r["anchors"].split(",")))
        check(
            members <= refs[p]
            and len(members) == int(r["count"])
            and key not in plan
            and members not in by_panel[p],
            "duplicate plan",
        )
        check(
            members == {u.unit[t] for t in r["kew"].split(",") if t}, "wrong plan keys"
        )
        plan[key] = members
        by_panel[p].add(members)
    cases = {}
    used = set()
    for r in read(directory / "clades.tsv.gz"):
        node = r["clade"]
        tips = selected.pop(node)
        check(
            len(tips) == int(r["leaves"])
            and tips == {u.unit[t] for t in r["kew"].split(",")},
            "wrong G10 interval",
        )
        keys = [(p, r[p]) for p in PANEL]
        check(
            all(plan[k] == tips & refs[k[0]] for k in keys),
            "wrong simultaneous removal",
        )
        lengths = [len(plan[k]) for k in keys]
        check(
            len(set.union(set(), *(plan[k] for k in keys))) == int(r["matched"])
            and sum(lengths) == int(r["roles"])
            and max(lengths) == int(r["maximum"]),
            "multiplicity",
        )
        cases[node] = keys
        used.update(keys)
    check(not selected and used == plan.keys(), "coverage")
    return extra, plan, cases


def reconstruct(u, scores, effects):
    extra, plan, cases = projection(u, scores)
    block = {x: b for b, g in u.blocks.items() for x in g}
    profiles, claims = original_profiles(STUDY, block, extra)
    flipped = defaultdict(lambda: defaultdict(set))

    def apply(r, action):
        p, n, x, q = key = tuple(r[k] for k in ("panel", "node", "unit", "question"))
        before, after = profiles[key], votes(r)
        check(
            before != after
            and all(a >= b for a, b in zip(before[:3], after[:3], strict=True)),
            "profile",
        )
        bit = (before[-1] ^ after[-1]) & 3
        if bit:
            check(bit == (1 if q == "I" else 2), "direction")
            group = flipped[action][(n, block[x]), bit]
            check((p, x) not in group, "repeated vote")
            group.add((p, x))

    unit = {(p, next(iter(m))): (p, k) for (p, k), m in plan.items() if len(m) == 1}
    verified(STUDY / "g54/scores", "changes.tsv.gz")
    for r in read(STUDY / "g54/scores/changes.tsv.gz"):
        key = r["panel"], r["anchor"]
        if key in unit:
            apply(r, unit[key])
    for r in read(scores / "changes.tsv.gz"):
        action = r["panel"], r["action"]
        check(len(plan[action]) >= 2, "not compound")
        apply(r, action)
    weighted = {}
    for (p, k), edits in flipped.items():
        for (pair, b), change in edits.items():
            old = {x for x in claims[pair][b] if x[0] == p}
            after = old ^ change
            if len(old) != len(after):
                weighted[p, k, *pair, b] = len(old), len(after)
    verified(effects, "support.tsv.gz", "blocks.tsv.gz")
    for r in read(effects / "support.tsv.gz"):
        key = (
            r["panel"],
            r["action"],
            r["node"],
            r["block"],
            1 if r["question"] == "I" else 2,
        )
        check(weighted.pop(key) == (int(r["before"]), int(r["after"])), "support")
    check(not weighted, "missing support changes")

    def mask(w):
        return sum(v << i for i, v in enumerate(project(w)))

    demands = {}
    moves = defaultdict(set)
    for node, actions in cases.items():
        joint = defaultdict(set)
        for action in actions:
            for key, change in flipped[action].items():
                joint[key].update(change)
        for (pair, b), w in joint.items():
            before = claims[pair][b]
            a, v = mask(before), mask(before ^ w)
            if a != v:
                demands[node, *pair, b] = a, v
            if bool(a) != bool(v):
                moves[node].add((*pair, "in" if b == 1 else "out"))
    for r in read(effects / "blocks.tsv.gz"):
        key = r["clade"], r["node"], r["block"], 1 if r["question"] == "I" else 2
        a, b = demands.pop(key)
        check(
            (a, b, int(bool(a) != bool(b)))
            == tuple(int(r[k]) for k in ("before", "after", "altered")),
            "incorrect block effect",
        )
    check(not demands, "incomplete effects")
    return claims, moves, sorted(cases)


def compare(u, claims, moves, labels, data, layer):
    whole = baseline(u, layer)[0]
    original = {
        k: sum(b for b in (1, 2) if claims[k][b]) for k in whole.frame.variables()
    }
    changes = {n: {s for s in edits if s[:2] in original} for n, edits in moves.items()}
    series = Series(whole, original, changes, "split")
    prior = {
        r["node"]: r["id"]
        for r in read(STUDY / "g40/results/new.tsv.gz")
        if r["layer"] == layer and r["policy"] == "split_deferred"
    }

    def items(name):
        return [r for r in data[name] if r["layer"] == layer]

    index = {r["clade"]: int(r["index"]) for r in items("index")}
    check(set(index) == set(labels) | {""} and not index[""], "index coverage")
    seen = {}
    inverse = defaultdict(list)
    for k in ["", *labels]:
        group = frozenset(changes.get(k, set()))
        check(seen.setdefault(group, len(seen)) == index[k], "wrong action class")
        if k:
            inverse[index[k]].append(k)
    results = items("cohorts")
    records = {r["node"]: r for r in items("groups")}
    check(prior.keys() == records.keys(), "membership coverage")
    check(len(results) == len(seen), "extra cohorts")
    lost = Counter()
    changed = Counter()
    viable = Counter()
    expected = set()
    hard = 0
    for edits, i in seen.items():
        v, _, members, _ = series.derive(edits)
        row = results[i]
        check(
            int(row["index"]) == i
            and int(row["clades"]) == len(inverse[i])
            and tuple(row[k] for k in COMPARE) == tuple(map(str, v)),
            "different layer solution",
        )
        if not v[1]:
            hard += len(inverse[i])
        for n, k in prior.items():
            if members.get(n) == k:
                continue
            (changed if n in members else lost)[n] += len(inverse[i])
            if not v[1]:
                viable[n] += len(inverse[i])
            if records[n]["prior"] == "1":
                expected.update(
                    (n, c, int(not v[1]), "changed" if n in members else "lost")
                    for c in inverse[i]
                )
    for n, r in records.items():
        check(
            r["original"] == prior[n]
            and lost[n] == int(r["lost"])
            and changed[n] == int(r["changed"])
            and (str(viable[n]) if hard else "") == r["hard_failed"],
            "wrong group total",
        )
    for r in items("counterexamples"):
        expected.remove((r["node"], r["clade"], int(r["hard"]), r["state"]))
    check(not expected, "lost counterexamples")
    print(
        layer,
        len(index) - 1,
        len(seen),
        hard,
        len(items("counterexamples")),
        flush=True,
    )


def main(scores, effects, results):
    u = Universe(STUDY)
    claims, moves, labels = reconstruct(u, scores, effects)
    records = tables(results)
    for layer in ("working", "strict"):
        compare(u, claims, moves, labels, records, layer)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("scores", "effects", "results"):
        parser.add_argument("--" + name, type=Path, default=HERE / name)
    main(**vars(parser.parse_args()))
