"""Rebuild G54 roles and direct requirements by withdrawing a named anchor in all studies."""

from collections import Counter, defaultdict
from itertools import groupby
from operator import itemgetter

from study.g40.constraints.history import LAYERS, check, read, verified
from study.g40.constraints.provenance import STUDIES
from study.g49.independent.merge import original, selected, votes

POLICIES = {"split": 1, "whole": 4}


def registration(u):
    by_study = {v: k for k, v in STUDIES.items()}
    references = defaultdict(set)
    extra = {}
    for row in read(u.study / "voucher2/incidence.tsv.gz"):
        raw = row["record"]
        unit = u.unit[raw]
        if raw in u.focal:
            check(row["study"] == "kew4", "anchor publication")
            continue
        p = by_study[row["study"]]
        if u.focal.intersection(u.records[unit]):
            check(unit not in references[p], "duplicate anchor")
            references[p].add(unit)
        else:
            check((unit, p) not in extra, "duplicate candidate")
            extra[unit, p] = raw, row["tip"]
    ancestors, children, parent = {}, defaultdict(list), {}
    study = u.study
    verified(study / "g27/g23/inputs", "scaffold.tsv.gz")
    for r in read(study / "g27/g23/inputs/scaffold.tsv.gz"):
        k, p = r["node"], r["parent"]
        parent[k] = p
        children[p].append(k)
        if r["sample"]:
            path = set()
            x = k
            while x:
                path.add(x)
                x = parent[x]
            check(r["id"] in u.focal, "non-Kew scaffold tip")
            ancestors[u.unit[r["id"]]] = path
    check(len(ancestors) == len(u.focal), "missing reference")
    return references, extra, ancestors, children, parent


def role(branch, k, q, children, parent):
    if k not in branch:
        if parent[k] in branch:
            return "C"
        check(q == "O", "I has no outside region")
        return "D"
    if q == "O":
        return "A"
    left, right = children[k]
    check((left in branch) ^ (right in branch), "ambiguous child")
    return "L" if left in branch else "R"


def original_profiles(study, units, extra):
    verified(study / "g40/scores", "profiles.tsv.gz")
    by_item = {}
    suppliers = defaultdict(lambda: defaultdict(set))
    for r in read(study / "g40/scores/profiles.tsv.gz"):
        key = r["panel"], r["node"], r["unit"], r["question"]
        p, k, x, q = key
        check(
            extra[x, p] == (r["record"], r["tip"])
            and key not in by_item
            and q in ("O", "I"),
            "candidate identity",
        )
        values = votes(r)
        by_item[key] = values
        for b in (1, 2, 4, 8):
            if values[-1] & b:
                suppliers[k, units[x]][b].add((p, x))
    return by_item, suppliers


def reason(old, new):
    if new[0] < 2:
        return "single" if new[0] else "none"
    if min(new[1:3]) < 2:
        return "half_single" if min(new[1:3]) else "half_absent"
    return "vote" if new[3:6] != old[3:6] else "coverage"


def convert(u):
    refs, extra, paths, children, parent = registration(u)
    study = u.study
    units = {x: b for b, v in u.blocks.items() for x in v}
    here = study / "g54/scores"
    verified(
        here, "anchors.tsv.gz", "blocks.tsv.gz", "changes.tsv.gz", "movements.tsv.gz"
    )
    by_item, suppliers = original_profiles(study, units, extra)
    before = original(study, "g40")
    for layer in LAYERS:
        for pair, expected in before[layer].items():
            check(sum(suppliers.get(pair, {})) == expected, "zero-removal mask")
    counts = Counter()
    movement = Counter()
    blocks = Counter()
    edited = {(layer, s): defaultdict(list) for layer in LAYERS for s in POLICIES}
    last = ""
    for a, rows in groupby(read(here / "changes.tsv.gz"), itemgetter("anchor")):
        check(last < a and a in paths, "anchor order")
        last = a
        changed = defaultdict(lambda: defaultdict(set))
        seen = set()
        for r in rows:
            k, p, x, q = r["node"], r["panel"], r["unit"], r["question"]
            key = p, k, x, q
            check(a in refs[p] and key not in seen, "unregistered or duplicate change")
            seen.add(key)
            z = role(paths[a], k, q, children, parent)
            old = by_item[key]
            new = votes(r)
            check(
                old[:6] != new[:6] and all(x >= y for x, y in zip(old[:3], new[:3])),
                "coverage must not increase",
            )
            counts[a, p] += 1
            movement[p, q, z, reason(old, new), old[-1], new[-1]] += 1
            for b in (1, 2, 4, 8):
                if (old[-1] ^ new[-1]) & b:
                    changed[k, units[x]][b].add((p, x))
        for pair, flips in changed.items():
            supporters = suppliers.get(pair, {})
            base = sum(supporters)
            revised = sum(selected(supporters, flips))
            if revised == base:
                continue
            for layer, initial in before.items():
                if pair not in initial:
                    continue
                check(base == initial[pair], "old block identity")
                blocks[a, layer, *pair, str(base), str(revised)] += 1
                for scope, bit in POLICIES.items():
                    for i, act in ((bit, "in"), (bit * 2, "out")):
                        if (base ^ revised) & i:
                            edited[layer, scope][a].append((*pair, act))
    expected = Counter(tuple(r.values()) for r in read(here / "blocks.tsv.gz"))
    check(expected == blocks, "incomplete block changes")
    recorded = Counter()
    for r in read(here / "movements.tsv.gz"):
        key = tuple(r.values())[:4] + (int(r["before"]), int(r["after"]))
        recorded[key] += int(r["count"])
    check(recorded == movement, "role counts")
    free = set(paths)
    for r in read(here / "anchors.tsv.gz"):
        a = r["anchor"]
        free.remove(a)
        check(u.unit[r["kew"]] == a and r["kew"] in u.focal, "raw anchor")
        check(
            {p for p in STUDIES if a in refs[p]}
            == set(filter(None, r["panels"].split(",")))
            and all(counts[a, p] == int(r[p]) for p in STUDIES),
            "intervention coverage",
        )
    check(not free, "missing anchors")
    print(
        "changes, block deltas, roles",
        counts.total(),
        len(blocks),
        len(movement),
        flush=True,
    )
    return ["", *sorted(paths)], before, edited
