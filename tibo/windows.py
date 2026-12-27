"""G31 selection on registered problem sets, independent of taxon labels."""

import json
from collections import Counter, defaultdict
from math import isclose

from .benchmark import deliver
from .challenge import outcome
from .exterior import combined
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.tree import Index
from .window_counts import (
    DIRECTIONS,
    G27,
    GROUPS,
    HOME,
    INPUTS,
    PAIRS,
    RELEVANT,
    RESULTS,
    ROOT,
    SIDES,
    VERSION,
    VOTES,
    WINDOWS,
    ZONES,
    Scope,
    Tapes,
    check_pairs,
    independent,
    measure,
)

COUNTS = HOME / "counts"
LAYERS = ("working", "strict")
WINDOWS_USED = ("M", "S", "N")
PATTERN = dict(zip("MBKZ.", GROUPS, strict=True))
G28 = ROOT / "study/g28/results"


def recount(paired, own, review=None, out=COUNTS, verify=True):
    scope = Scope()
    tapes = Tapes(scope, paired, own)
    stats, cover, changes = measure(tapes, scope, True)
    check_pairs(stats)
    if review:
        independent(stats, cover, review)
    identity = tapes.partition(scope)
    summary = {
        "version": VERSION,
        "partition_tests": identity,
        "trials": tapes.digests,
        "order": tapes.order,
        "inputs": check_file(INPUTS / "manifest.json"),
        "paired": check_file(paired / "trials.json"),
        "native": check_file(own / "trials.json"),
    }
    deliver(
        out,
        dict(panels=stats, coverage=cover, effects=changes, **{"index.json": dump(summary)}),
        verify,
    )


def collect(folder=COUNTS):
    verify_files(folder, ("index.json", "panels.tsv.gz", "coverage.tsv.gz", "effects.tsv.gz"))
    meta = json.loads((folder / "index.json").read_text())
    ensure(
        meta["version"] == VERSION
        and meta["inputs"] == check_file(INPUTS / "manifest.json")
        and meta["paired"] == json.loads((G27.parent / "transcripts.json").read_text())["g25"]["new"]
        and len(set(meta["order"])) == len(meta["order"]) == 353
        and len(meta["trials"]) == 6,
        "tape metadata",
    )
    scope = Scope()
    cover = {}
    for r in rows(folder / "coverage.tsv.gz"):
        test = r["test"]
        ensure(
            test not in cover
            and r["policy"] == scope.tests[test]["policy"]
            and len(r["pattern"]) == 353,
            "coverage ledger",
        )
        counts = Counter(PATTERN[b] for b in r["pattern"])
        ensure(all(counts[k] == int(r[k]) for k in GROUPS), "coverage split")
        cover[test] = r
    ensure(cover.keys() == scope.tests.keys(), "missing coverage")
    panels = {}
    for r in rows(folder / "panels.tsv.gz"):
        t, s, w = r["test"], r["side"], r["window"]
        ensure((t, s, w) not in panels and s in SIDES and w in WINDOWS, "unexpected evidence")
        mask = (
            "M" if w in ("M", "S") else ("M" if w == "N" else "") + "B" + ("K" if s == "left" else "Z")
        )
        group = cover[t]["pattern"]
        n = int(r["usable"])
        ensure(n == int(r["n0"]) + int(r["n1"]), "wrong total")
        for key, num in (("vote", n), ("half0", int(r["n0"])), ("half1", int(r["n1"]))):
            ensure(
                r[key] in (("missing",) if not num else ("single",) if num == 1 else VOTES[:4]),
                "misclassified evidence",
            )
        for b in range(2):
            ensure(int(r[f"n{b}"]) == sum(c in mask for c in group[b::2]), "half order")
        if n:
            ensure(
                all(0 <= float(r[a]) <= 1 and int(r["count_" + a]) >= 0 for a in DIRECTIONS)
                and abs(sum(float(r[a]) for a in DIRECTIONS) - 1) < 1e-14,
                "invalid direction shares",
            )
        else:
            ensure(
                all(not r[a] and not int(r["count_" + a]) for a in DIRECTIONS),
                "missing treated as a vote",
            )
        for a in DIRECTIONS[:3]:
            q = r["min_" + a]
            if n < 2:
                ensure(q == "", "ineligible minimum")
            else:
                value = float(q)
                ensure(
                    0 <= value <= float(r[a]) and (value == 0.5 or (value > 0.5) == (r["vote"] == a)),
                    "invalid deletion threshold",
                )
        panels[t, s, w] = r
    ensure(len(panels) == len(cover) * len(WINDOWS) * 2, "incomplete comparisons")
    check_pairs(list(panels.values()))
    effects = {}
    for r in rows(folder / "effects.tsv.gz"):
        key = r["test"], r["side"]
        ensure(key not in effects, "duplicate effect")
        effects[key] = r
        block = {w: panels[r["test"], r["side"], w] for w in WINDOWS}
        for field in DIRECTIONS:
            for name in ("MS", "SN", "MN"):
                x, y = (block[q][field] for q in name)
                d = r[name + "_" + field]
                ensure(
                    (not d if not (x and y) else d and abs(float(y) - float(x) - float(d)) < 5e-16),
                    "wrong effect",
                )
            cnt = "count_" + field
            ensure(
                int(block["N"][cnt]) == int(block["S"][cnt]) + int(block["E"][cnt])
                and int(block["M"][cnt]) <= int(block["S"][cnt]),
                "direction totals",
            )

            def weighted(w, records=block, axis=field):
                return int(records[w]["usable"]) * float(records[w][axis] or 0)

            ensure(
                isclose(weighted("N"), weighted("S") + weighted("E"), abs_tol=1e-13, rel_tol=1e-14),
                "weighted agreement",
            )
    ensure(len(effects) == len(cover) * 2, "missing effect")
    return scope, panels, cover, effects, meta


def transitions(scope, p):
    counts = Counter()
    for k, r in scope.tests.items():
        for s in SIDES:
            for x, y in ("MS", "SN", "MN"):
                counts[r["policy"], s, x + y, p[k, s, x]["vote"], p[k, s, y]["vote"]] += 1
    for policy in PAIRS:
        for side in SIDES:
            for pair in ("MS", "SN", "MN"):
                for old in VOTES:
                    yield dict(
                        policy=policy,
                        side=side,
                        change=pair,
                        before=old,
                        **{new: counts[policy, side, pair, old, new] for new in VOTES},
                    )


def cases(scope, panels):
    for case in scope.cases:
        base = {key: case[key] for key in ("origin", "node", "branch", "test", "policy", *ZONES)}
        for w in WINDOWS:

            def state(k, measure="vote", window=w):
                if not scope.sizes[k][-1]:
                    return "unavailable"
                return outcome(*(panels[k, s, window][measure] for s in SIDES))

            result = {name + "_result": state(base[name]) for name in ZONES}
            for part in ("vote", "half0", "half1"):
                result[part] = combined([state(base[name], part) for name in RELEVANT])
            yield dict(**base, window=w, **result)


def classify(scope, p, controls):
    previous = list(rows(G27 / "results/decisions.tsv.gz"))
    projection = {r["node"]: r for r in rows(G28 / "disputed.tsv")}
    detail = defaultdict(list)
    for c in controls:
        detail[c["node"], c["window"]].append(c)
    checks = defaultdict(set)
    for case in scope.cases:
        checks[case["node"]].update(case[f] for f in RELEVANT)
    ensure(
        len(previous) == 20473 and len(projection) == 469 and checks.keys() <= projection.keys(),
        "candidate coverage",
    )
    causes = []
    decisions = []
    for old in previous:
        n = old["node"]
        disputed = bool(int(old["contexts"]))
        ensure(disputed == (n in projection), "incorrect dispute ledger")
        keys = sorted(checks.get(n, ()))
        row = {a: old[a] for a in ("node", "id", "kew_cross", "other_cross", "g11", "g11_pass")}
        row.update(disputed=int(disputed), contexts=len(detail.get((n, "M"), ())), distinct=len(keys))
        for level in LAYERS:
            if disputed:
                ref = projection[n]
                ensure(
                    old["id"] == ref["id"] and (ref[level] != "outside_layer") == bool(int(old[level])),
                    "wrong G28 source",
                )
            row["g28_" + level] = projection[n][level] if disputed and int(old[level]) else ""
        for w in WINDOWS:
            matches = detail.get((n, w), ())
            status = combined([item["vote"] for item in matches])
            tests = [(k, s, p[k, s, w]["vote"]) for k in keys for s in SIDES]
            adverse = [q for q in tests if q[2] in ("xy", "yz")]
            rest = [q for q in tests if q[2] != "xz"]
            ensure(
                (status == "counter") == bool(adverse)
                and (status in ("supports", "not_tested")) == (not rest),
                "aggregation rules",
            )
            row[w] = status
            row[w + "_halves"] = (
                int(all(item[b] == "supports" for item in matches for b in ("half0", "half1")))
                if matches
                else ""
            )
            if w == "E":
                continue
            for level, failed in zip(LAYERS, (adverse, rest), strict=True):
                before = int(old[level])
                keep = int(bool(before) and not failed)
                if w == "M":
                    ensure(keep == before, "matched review changed previous layer")
                row[w + "_" + level] = keep
                if before and not keep:
                    for test, s, vote in failed:
                        causes.append(
                            {
                                "node": n,
                                "window": w,
                                "level": level,
                                "test": test,
                                "side": s,
                                "vote": vote,
                            }
                        )
            ensure(row[w + "_working"] >= row[w + "_strict"], "strict outside working")
        decisions.append(row)
    ensure(sum(r["M_strict"] for r in decisions if r["disputed"]) == 31, "wrong baseline")
    return decisions, causes


def align(disputed, causes, delta, meta, folder):
    archive = {r["node"]: r for r in disputed}
    reference = list(rows(folder / "candidates.tsv"))
    ensure(len(archive) == len(reference) == 469, "independent targets")
    for r in reference:
        other = archive.pop(r["node"])
        for field, value in r.items():
            if field in WINDOWS_USED:
                value = {"untested": "not_tested", "reverse": "counter", "all_xz": "supports"}.get(
                    value, value
                )
                if value == "incomplete":
                    ensure(other[field] in ("open", "insufficient", "unavailable"), "unverified query")
                    continue
            ensure(str(other[field]) == value, "independent target differs " + field)
    for key, items in (("blockers", causes), ("changes", delta)):
        ensure(
            sorted(tsv(items).splitlines())
            == sorted((folder / (key + ".tsv")).read_text().splitlines()),
            "independent " + key,
        )
    tapes = {r["file"]: r for r in rows(folder / "tapes.tsv")}
    ensure(
        len(tapes) == 6
        and all(
            int(tapes[r["file"]]["bytes"]) == r["bytes"] and tapes[r["file"]]["sha256"] == r["sha256"]
            for r in meta["trials"]
        ),
        "independent tapes",
    )


def hierarchy(decisions, w, level, whole):
    """Restrict a G27 tree, or restrict the corresponding unique G28 groups."""
    subset = {r["node"]: r for r in decisions if r["M_" + level]}
    tree = Index(rows((G28 if whole else G27 / "results") / (level + ".tsv.gz")))
    keep = {tree.root, *tree.leaf.values()}
    lost = []
    expected = set(subset)
    if whole:
        expected = {
            r["node"]
            for r in rows(G28 / "claims.tsv.gz")
            if r["layer"] == level and r["status"] == "one"
        }
    for k in tree.pre:
        if k in keep:
            continue
        r = tree.records[k]
        source = r["source"]
        expected.remove(source)
        decision = subset[source]
        ensure(decision["id"] == r["target" if whole else "id"], "changed group")
        if decision[w + "_" + level]:
            keep.add(k)
        else:
            lost.append(source)
    ensure(not expected, "untraced groups")
    new = Index(tree.contraction(keep))
    ensure(
        tree.tips == new.tips and all(tree.bounds[k] == new.bounds[k] for k in new.pre),
        "changed membership",
    )
    tally = {
        "terminals": len(new.leaf),
        "nonroot": len(keep) - len(new.leaf) - 1,
        "withdrawn": sorted(lost),
        "root_fan": len(new.children[new.root]),
        "largest_fan": max(map(len, new.children.values())),
    }
    return new, tally


def products(folder=COUNTS, review=HOME / "independent"):
    scope, panels, coverage, _, meta = collect(folder)
    controls = list(cases(scope, panels))
    decisions, causes = classify(scope, panels, controls)
    disputed = [r for r in decisions if r["disputed"]]
    shifts = list(transitions(scope, panels))
    align(disputed, causes, shifts, meta, review)
    results = {
        "decisions": decisions,
        "contexts": controls,
        "blockers.tsv": tsv(causes),
        "disputed.tsv": tsv(disputed),
        "transitions.tsv": tsv(shifts),
    }
    summary = {
        "version": VERSION,
        "inputs": check_file(folder / "manifest.json"),
        "origins": Counter(c["origin"] for c in scope.cases),
        "cases": len(scope.cases),
        "targets": sum(bool(r["contexts"]) for r in disputed),
        "tests": len(scope.tests),
        "measured": sum(int(r["usable"]) for r in panels.values() if r["window"] == "N"),
        "cells": len(scope.tests) * len(SIDES) * len(meta["order"]),
        "visibility": {q: sum(int(r[q]) for r in coverage.values()) for q in GROUPS},
        "by_window": {},
        "trees": {},
    }
    for w in WINDOWS_USED:
        stats = summary["by_window"][w] = {}
        for level in LAYERS:
            active = [r for r in disputed if r[w + "_" + level]]
            stats[level] = {
                "disputed": len(active),
                "tested": sum(bool(r["contexts"]) for r in active),
                "halves": sum(r[w + "_halves"] == 1 for r in active),
                "kew": sum(int(r["kew_cross"]) for r in active),
                "other": sum(int(r["other_cross"]) for r in active),
                "unique": sum(r["g28_" + level] == "one" for r in active),
            }
            if w == "M":
                continue
            for whole in (False, True):
                tree, tally = hierarchy(decisions, w, level, whole)
                key = f"{w}{'_whole' if whole else ''}_{level}"
                summary["trees"][key] = tally
                results[key] = [tree.records[k] for k in tree.pre]
                results[key + ".nwk"] = tree.newick()
    results["summary.json"] = dump(summary)
    return results


def edition(folder=RESULTS, verify=True, cards=COUNTS):
    return deliver(folder, products(cards), verify)
