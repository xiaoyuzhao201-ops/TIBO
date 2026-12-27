"""G33. Comparisons to Kew 3.0 can only contract the G31 N hierarchies."""

from collections import Counter, defaultdict

from .benchmark import deliver
from .kew_prior import COUNTS, G31, INPUTS, RESULTS, VERSION, ZONES
from .kew_votes import collect
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.tree import Index
from .window_counts import SIDES, WINDOWS
from .windows import G28, LAYERS

FILTERS = ("M", "N", "MN")
PRIMARY = ZONES[:3]
COUNTER = ("xy", "yz")
DIRECTIONS = ("xz", *COUNTER)


def state(votes):
    if not votes:
        return "not_tested"
    if any(v in COUNTER for v in votes):
        return "counter"
    return "supports" if all(v == "xz" for v in votes) else "insufficient"


def values(tests, panels, w, field="vote"):
    return [
        (q, s, v, panels[q, s, v][field] if q else "missing") for q in tests for s in SIDES for v in w
    ]


def layer_entry(status, was_working, was_strict):
    return int(was_working and status != "counter"), int(
        was_strict and status in ("supports", "not_tested")
    )


def grade(scope, panels):
    orig = {r["node"]: r for r in rows(G31 / "decisions.tsv.gz") if int(r["N_working"])}
    claims = {(r["node"], r["layer"]): r for r in rows(G28 / "claims.tsv.gz")}
    groups = defaultdict(set)
    cases = []
    for r in scope.cases:
        keys = sorted({r[z] for z in PRIMARY})
        groups[r["node"]].update(keys)
        item = {"node": r["node"], "b_sha256": r["b_sha256"]}
        for f in (*WINDOWS, "MN"):
            checks = values(keys, panels, f)
            item[f] = state([v for *_, v in checks])
            item[f + "_halves"] = int(
                all(v == "xz" for k in ("half0", "half1") for *_, v in values(keys, panels, f, k))
            )
            item[f + "_divergent"] = int(
                any(
                    len({panels[q, s, v]["vote"] for s in SIDES}) == 2
                    and all(panels[q, s, v]["vote"] in DIRECTIONS for s in SIDES)
                    for q in keys
                    if q
                    for v in f
                )
            )
        cases.append(item)
    decisions = []
    blockers = []
    for r in scope.candidates:
        n = r["node"]
        o = orig.pop(n)
        ensure(
            o["id"] == r["id"]
            and o["N_strict"] == r["strict"]
            and (n in groups) == (r["status"] == "crossing"),
            "candidate alignment",
        )
        tests = sorted(groups.get(n, ()))
        d = {k: r[k] for k in ("node", "id", "full", "projected", "status", "opponents")}
        d.update(
            tests=sum(bool(k) for k in tests),
            original_strict=int(r["strict"]),
            disputed=int(o["disputed"]),
            kew_cross=int(o["kew_cross"]),
            other_cross=int(o["other_cross"]),
            g11=o["g11"],
            g11_pass=o["g11_pass"],
            old_halves=o["N_halves"],
        )
        for layer in LAYERS:
            if not int(o["N_" + layer]):
                d["g28_" + layer] = ""
                continue
            c = claims[n, layer]
            ensure(c["target"] == o["id"], "wrong G28 projection")
            d["g28_" + layer] = c["status"]
        for f in (*WINDOWS, "MN"):
            checks = values(tests, panels, f)
            status = state([v for *_, v in checks])
            d[f] = status
            d[f + "_halves"] = (
                int(all(v == "xz" for k in ("half0", "half1") for *_, v in values(tests, panels, f, k)))
                if tests
                else ""
            )
            if f not in FILTERS:
                continue
            work, strict = layer_entry(status, True, int(r["strict"]))
            d[f + "_working"] = work
            d[f + "_strict"] = strict
            if f == "MN":
                for q, s, w, v in checks:
                    if v in COUNTER or (int(r["strict"]) and v != "xz"):
                        blockers.append(
                            {
                                "node": n,
                                "test": q,
                                "side": s,
                                "window": w,
                                "vote": v,
                                "working": int(v in COUNTER),
                                "strict": int(r["strict"]),
                            }
                        )
        for layer in LAYERS:
            ensure(d["MN_" + layer] == min(d[w + "_" + layer] for w in "MN"), "joint filter invariant")
        decisions.append(d)
    ensure(
        not orig
        and len(groups) == 248
        and sum(r["disputed"] * r["original_strict"] for r in decisions) == 24,
        "lost G31 decisions",
    )
    return decisions, cases, blockers


def restrict(decisions, flt, level, whole):
    source = G31 / ("N_" + ("whole_" if whole else "") + level + ".tsv.gz")
    tree = Index(rows(source))
    keep = {tree.root, *tree.leaf.values()}
    target = {
        r["node"]: r
        for r in decisions
        if (level == "working" or r["original_strict"]) and (not whole or r["g28_" + level] == "one")
    }
    lost = []
    for k in tree.pre:
        if k in keep:
            continue
        r = tree.records[k]
        key = r["source"]
        d = target.pop(key)
        ensure(d["id"] == r["target" if whole else "id"], "changed tree source")
        if d[flt + "_" + level]:
            keep.add(k)
        else:
            lost.append(key)
    ensure(not target, "unaccounted anchor")
    new = Index(tree.contraction(keep))
    ensure(
        len(tree.tips) == (22005 if whole else 20475)
        and tree.tips == new.tips
        and all(tree.bounds[k] == new.bounds[k] for k in new.pre),
        "changed terminal membership",
    )
    stats = {
        "terminals": len(new.leaf),
        "nonroot": len(new.pre) - len(new.leaf) - 1,
        "removed": len(lost),
        "root_degree": len(new.children[new.root]),
        "max_degree": max(map(len, new.children.values())),
    }
    return new, stats


def report(kept, layer):
    new = [r for r in kept if r["status"] == "crossing"]
    old = [r for r in kept if r["disputed"]]
    union = [r for r in kept if r["status"] == "crossing" or r["disputed"]]
    return {
        "count": len(kept),
        "kew3": len(new),
        "earlier": len(old),
        "both": len(new) + len(old) - len(union),
        "all_disputes": len(union),
        "kew4": sum(r["kew_cross"] for r in old),
        "other": sum(r["other_cross"] for r in old),
        "unique": sum(r["g28_" + layer] == "one" for r in kept),
        "new_projection": Counter(r["g28_" + layer] for r in new),
        "joint_projection": Counter(r["g28_" + layer] for r in union),
    }


def contrasts(scope, panels):
    use = defaultdict(set)
    for c in scope.cases:
        for zone in ZONES:
            if c[zone]:
                use[c[zone]].add(zone)
    for t in scope.tests:
        row = {
            "test": t,
            "zones": ",".join(z for z in ZONES if z in use[t]),
            "primary": int(bool(use[t].intersection(PRIMARY))),
        }
        for w in WINDOWS:
            a, b = (panels[t, s, w]["vote"] for s in SIDES)
            row[w + "_left"] = a
            row[w + "_right"] = b
            row[w + "_opposed"] = int(a != b and a in DIRECTIONS and b in DIRECTIONS)
        for s in SIDES:
            a, b = (panels[t, s, w]["vote"] for w in "MN")
            row[s + "_flip"] = int(a != b and a in DIRECTIONS and b in DIRECTIONS)
        yield row


def edition(folder=RESULTS, counts=COUNTS, verify=True):
    scope, panels, _, meta = collect(counts)
    decisions, cases, blocked = grade(scope, panels)
    comparisons = list(contrasts(scope, panels))
    disputed = [r for r in decisions if r["status"] == "crossing" or r["disputed"]]
    winners = [r for r in disputed if r["MN_strict"]]
    tables = dict(
        decisions=decisions,
        cases=cases,
        blockers=blocked,
        contrasts=comparisons,
        **{"disputed.tsv": tsv(disputed), "retained.tsv": tsv(winners)},
    )
    stats = {
        "version": VERSION,
        "inputs": check_file(INPUTS / "manifest.json"),
        "counts": check_file(counts / "manifest.json"),
        "loci": len(meta["loci"]),
        "queries": len(scope.tests),
        "primary": sum(r["primary"] for r in comparisons),
        "cells": sum(t["bytes"] // 40 for t in meta["trials"]),
        "measured": {
            s + w: sum(
                int(r["usable"]) for (_, side, win), r in panels.items() if side == s and win == w
            )
            for s in SIDES
            for w in "MN"
        },
        "votes": {
            w: dict(Counter(r[w] for r in decisions if r["status"] == "crossing"))
            for w in (*WINDOWS, "MN")
        },
        "opposed": {
            k: sum(q[k] for q in comparisons if q["primary"])
            for k in ("M_opposed", "N_opposed", "left_flip", "right_flip")
        },
        "per_filter": {},
        "trees": {},
    }
    for flt in FILTERS:
        for level in LAYERS:
            key = flt + "_" + level
            stats["per_filter"][key] = report([r for r in decisions if r[key]], level)
    # Only the conjunction is a new edition. M alone and N alone are diagnostics.
    for level in LAYERS:
        for whole in (False, True):
            name = ("whole_" if whole else "") + level
            tree, info = restrict(decisions, "MN", level, whole)
            ensure(
                info["nonroot"] == stats["per_filter"]["MN_" + level]["unique" if whole else "count"],
                "projection total",
            )
            stats["trees"][name] = info
            tables[name] = [tree.records[k] for k in tree.pre]
            tables[name + ".nwk"] = tree.newick()
    tables["summary.json"] = dump(stats)
    deliver(folder, tables, verify)
    return stats
