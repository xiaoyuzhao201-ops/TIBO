"""G27. Compare ordered members and integer observations before comparing votes."""

import json
from collections import Counter, defaultdict
from math import prod

from . import challenge as c
from .scoped import (
    BEFORE,
    EXTRA,
    ROLES,
    STAGES,
    VERSION,
    encode,
    index,
    ledger,
    scope,
    tab,
)
from .systematics import check_file, dump, ensure, tsv


def arm_sets(folder, stage):
    """Return complete bit sets, including exclusions for fixed triples and local D."""
    masks = defaultdict(int)
    for r in tab(folder, "matching"):
        key = r["peer"], r["policy"]
        bit = 1 << (int(r["left"]) - 1)
        ensure(not bit & masks[key], "repeated leaf")
        masks[key] |= bit
    for r, row in zip(tab(folder, "comparisons"), tab(folder, "matrix"), strict=True):
        key = r["peer"], r["policy"]
        test = r["test"]
        u = masks[key]
        x, z, y = (index(row[k]) for k in ROLES[:3])
        ensure(
            r["test"] == row["test"]
            and u.bit_count() == int(r["n"])
            and not ((x & z) | (x & y) | (z & y) | ((x | z | y) & ~u)),
            "misaligned masks",
        )
        rest = u ^ (x | z | y)
        specified = index(row["d" if stage == "g25" else "exclude"])
        ensure(
            not specified & ~rest and row.get("mode", "exclude") in ("exclude", "include"),
            "invalid exterior",
        )
        d = specified if row.get("mode") == "include" else rest ^ specified
        parts = x, z, y, d
        ensure(
            all(f.bit_count() == int(r[k]) for f, k in zip(parts, ROLES, strict=True)),
            "inconsistent count",
        )
        yield key, test, parts


def inclusion(left, right):
    """Return the changed region, requiring a true subset and a single added unit."""
    ensure(len(left) == len(right) == 4, "expected four regions")
    additions = [k for k, (a, b) in enumerate(zip(left, right, strict=True)) if a != b]
    if not additions:
        return ""
    ensure(len(additions) == 1, "changed two regions")
    i = additions[0]
    ensure((left[i] ^ right[i]) == EXTRA and not (sum(left) & EXTRA), "wrong registration change")
    return ROLES[i]


def membership(root, stage):
    assertions = {}
    if stage == "g25":
        for r in scope("queries"):
            assertions[r["prior_g25"]] = r["projected_g25"], r["added_side"], r["old_sha"], r["new_sha"]
    elif stage == "g24":
        for r in scope("g24"):
            if r["prior_test"]:
                k = r["prior_test"]
                observation = (None, r["added_side"], None, r["scope_sha"])
                ensure(
                    assertions.setdefault(k, observation) == observation,
                    "different allocations to one query",
                )
    else:
        for r in scope("g23"):
            k = r["prior_test"]
            assertions[k] = k, r["added_side"], None, r["scope_sha"]
    old = arm_sets(BEFORE[stage] / "inputs", stage)
    new = arm_sets(root / stage / "inputs", stage)
    ids = set()
    mapping = {}
    # The roster and first-occurrence order both remain fixed for this correction.
    for (before, k, arms), (after, ref, parts) in zip(old, new, strict=True):
        ensure(before == after and ref not in ids, "different ordering or repeated question")
        ids.add(ref)
        expected = assertions.pop(k)
        region = inclusion(arms, parts)
        hashes = encode(arms), encode(parts)
        facts = ref, region, *hashes
        ensure(
            all(a is None or a == b for a, b in zip(expected, facts, strict=True)),
            "scope mismatch " + k,
        )
        ensure(not region or before[0] == "nuclear", "unexpected other study")
        mapping[k] = {
            "stage": stage,
            "peer": before[0],
            "policy": before[1],
            "prior": k,
            "current": ref,
            "added": region,
            "previous_members": hashes[0],
            "current_members": hashes[1],
        }
    ensure(not assertions and len(ids) == len(mapping), "missing questions")
    return mapping


def metrics(a, b, i):
    """Check the complete identity, per-direction inclusion and exact opportunity delta."""
    ensure(len(a) == len(b) == 8 and 0 <= i < 4, "invalid cell")
    if a == b:
        ensure(sum(a[4:]) == prod(a[:4]), "unbalanced unchanged observation")
        return (0, 0, 0, 0)
    ensure(
        all(
            u == v if j != i else v == u + 1 for j, (u, v) in enumerate(zip(a[:4], b[:4], strict=True))
        ),
        "different arms",
    )
    delta = tuple(v - u for u, v in zip(a[4:], b[4:], strict=True))
    ensure(min(delta) >= 0 and sum(delta) == prod(a[:i] + a[i + 1 : 4]), "invalid added quartets")
    ensure(sum(a[4:]) == prod(a[:4]) and sum(b[4:]) == prod(b[:4]), "unbalanced observation")
    return delta


def manifest(folder, source):
    meta = json.loads((folder / "trials.json").read_text())
    ensure(meta["inputs"] == check_file(source / "inputs/manifest.json"), "incompatible transcript")
    return meta


def trial_rows(root, stage, old_folder, new_folder, matching):
    """For each pair of mapped questions, compare all cells in original locus order."""
    before, after = BEFORE[stage], root / stage
    p = manifest(old_folder, before)
    q = manifest(new_folder, after)
    ensure(p["panels"] == q["panels"], "input trees differ")
    comparisons = {}
    for a, b in zip(p["trials"], q["trials"], strict=True):
        ensure(
            all(a[k] == b[k] for k in ("file", "profile", "peer", "policy", "side", "loci")),
            "unmatched profiles",
        )
        x, y = c.read_transcript(old_folder, a), c.read_transcript(new_folder, b)
        sides = ("left", "right") if a["side"] == "pair" else (a["side"],)
        n = len(a["loci"])
        stride = len(a["tests"]) * len(sides) * c.CELL.size
        ensure(len(x) == len(y) == n * stride, "incorrect dimensions")
        for j, (old, new) in enumerate(zip(a["tests"], b["tests"], strict=True)):
            r = matching[old]
            ensure(
                r["current"] == new and (r["peer"], r["policy"]) == (a["peer"], a["policy"]),
                "reused code",
            )
            i = ROLES.index(r["added"]) if r["added"] else -1
            for column, side in enumerate(sides):
                written = same = visible = gained = 0
                increments = [0, 0, 0, 0]
                start = (j * len(sides) + column) * c.CELL.size
                for pos in range(start, len(x), stride):
                    v, w = c.CELL.unpack_from(x, pos), c.CELL.unpack_from(y, pos)
                    same += all(v[:4])
                    if v == w:
                        ensure(sum(v[4:]) == prod(v[:4]), "unbalanced old counts")
                        continue
                    ensure(i >= 0, "different observation on identical question")
                    written += 1
                    delta = metrics(v, w, i)
                    for h, value in enumerate(delta):
                        increments[h] += value
                    if all(w[:4]):
                        visible += 1
                        gained += not all(v[:4])
                item = dict(
                    cells=n,
                    same_usable=same,
                    changed_cells=written,
                    changed_usable=visible,
                    newly_usable=gained,
                    **dict(zip(("xz", "xy", "yz", "unresolved"), increments, strict=True)),
                )
                token = old, a["profile"], side
                ensure(token not in comparisons, "duplicate panel result")
                comparisons[token] = item
    return comparisons


def evidence(folder):
    output = {}
    for r in tab(folder / "results", "evidence"):
        key = r["test"], r["profile"], r["side"]
        ensure(key not in output, "duplicate vote")
        output[key] = r
    return output


def compare_votes(root, stage, pairs, measures=None):
    old = evidence(BEFORE[stage])
    new = evidence(root / stage)
    details = []
    for key, a in old.items():
        former, profile, side = key
        row = pairs[former]
        ref = row["current"]
        b = new.pop((ref, profile, side))
        stats = {
            "cells": int(a["loci"]),
            "same_usable": int(a["usable"]),
            "newly_usable": int(b["usable"]) - int(a["usable"]),
        }
        ensure(stats["cells"] == int(b["loci"]) and stats["newly_usable"] >= 0, "lost a locus")
        for k in ("xz", "xy", "yz", "unresolved"):
            stats[k] = int(b["count_" + k]) - int(a["count_" + k])
            ensure(stats[k] >= 0, "lost an observed quartet")
        if not row["added"]:
            ensure(dict(a, test=ref) == b, "changed a vote with no scope change")
        if measures is not None:
            exact = measures.pop(key)
            ensure(all(exact[k] == v for k, v in stats.items()), "integer or locus disagreement")
            stats = exact
        identity = {
            "stage": stage,
            "peer": row["peer"],
            "policy": row["policy"],
            "prior": former,
            "current": ref,
            "added": row["added"],
            "profile": profile,
            "side": side,
        }
        details.append(
            dict(
                **identity,
                **stats,
                old_vote=a["vote"],
                new_vote=b["vote"],
                old_first=a["half0"],
                new_first=b["half0"],
                old_second=a["half1"],
                new_second=b["half1"],
            )
        )
    ensure(not new and not measures, "missing observations")
    return details


def use_counts(stored, details):
    """A short replay can check the coverage bounds; only the transcript proves the changes."""
    values = []
    for old, new in zip(stored, details, strict=True):
        ensure(all(old[k] == str(v) for k, v in new.items()), "unverified summary")
        available, changed, observed, added = (
            int(old[k]) for k in ("cells", "changed_cells", "changed_usable", "newly_usable")
        )
        ensure(
            0 <= added <= observed <= changed <= available
            and observed <= int(old["same_usable"]) + added,
            "invalid coverages",
        )
        ensure(old["added"] or not changed, "out-of-scope change")
        ensure(
            bool(observed) == any(int(old[k]) > 0 for k in ("xz", "xy", "yz", "unresolved")),
            "change without opportunity",
        )
        values.append(old)
    return values


def transitions(group):
    counts = {
        k: sum(int(r[k]) for r in group)
        for k in (
            "cells",
            "same_usable",
            "changed_cells",
            "changed_usable",
            "newly_usable",
            "xz",
            "xy",
            "yz",
            "unresolved",
        )
    }
    return dict(
        panels=len(group),
        **counts,
        changed_vote=sum(r["old_vote"] != r["new_vote"] for r in group),
        changed_halves=sum(
            r["old_first"] != r["new_first"] or r["old_second"] != r["new_second"] for r in group
        ),
    )


def decision_table(root):
    """Every stage of the existing local gate is compared before considering the final clades."""
    roster = {}
    difference = Counter()
    for name in ("initial", *STAGES):
        stage, part, table, flags = (
            ("g23", "inputs", "candidates", ("local", "published", "no_contrary", "genetic", "both"))
            if name == "initial"
            else (name, "results", "decisions", c.VIEWS if name == "g23" else ("working", "strict"))
        )
        old = tab(BEFORE[stage] / part, table)
        new = tab(root / stage / part, table)
        seen = set()
        for r, s in zip(old, new, strict=True):
            n = r["node"]
            out = roster.setdefault(n, {"node": n, "id": r["id"]})
            ensure(
                n not in seen and s["node"] == n and s["id"] == r["id"] == out["id"],
                "different candidates",
            )
            seen.add(n)
            for k in flags:
                x, y = r[k], s[k]
                ensure(x in ("0", "1") and y in ("0", "1"), "invalid layer flag")
                field = name + "_" + k
                out[field] = x + y
                if x != y:
                    difference[field] += 1
        ensure(len(seen) == len(roster) == 20473, "scope")
    for r in roster.values():
        r["changed"] = ",".join(
            k for k, v in r.items() if k not in ("node", "id") and v in ("01", "10")
        )
    return list(roster.values()), dict(difference)


def exterior_deltas(root):
    """Track controls by their actual applications, not just a hash of the original D."""
    previous = BEFORE["g25"] / "results"
    current = root / "g25/results"
    old_controls = ledger(tab(previous, "controls"), "context side view")
    new_controls = ledger(tab(current, "controls"), "context side view")
    ids = {}
    changes = []
    pairs = []
    for a, b in zip(tab(previous, "contexts"), tab(current, "contexts"), strict=True):
        match = {k: a[k] for k in ("origin", "node", "branch", "peer", "policy")}
        ensure(all(v == b[k] for k, v in match.items()), "context identity")
        prior, new = a["context"], b["context"]
        ensure(ids.setdefault(prior, new) == new, "ambiguous control ID")
        delta = {
            k: a[k] + " -> " + b[k]
            for k in (
                "base",
                "a",
                "b",
                "common",
                "fresh_a",
                "fresh_b",
                "main",
                "first",
                "second",
                "fresh",
                "common_loci",
            )
            if a[k] != b[k]
        }
        pairs.append(
            dict(
                **match,
                old_test=a["test"],
                new_test=b["test"],
                prior=prior,
                current=new,
                old_main=a["main"],
                new_main=b["main"],
                changed=",".join(delta),
            )
        )
    ensure(len(ids) == len(set(ids.values())) == 3321, "non-unique scopes")
    for k, a in old_controls.items():
        control, side, view = k
        now = ids[control]
        b = new_controls.pop((now, side, view))
        if a != dict(b, context=control):
            ensure(now != control, "different results for the same scope")
        states = tuple(k for k in ("usable", "vote", "half0", "half1", "n0", "n1") if a[k] != b[k])
        changes.append(
            {
                "prior": control,
                "current": now,
                "side": side,
                "view": view,
                "different": int(a != dict(b, context=control)),
                "changed": ",".join(states),
            }
        )
    ensure(not new_controls, "additional controls")
    return pairs, changes


def study(root, previous=None, current=None, stored=None):
    """Compare membership and fold all evidence back into the same candidate ledger."""
    full = previous is not None and current is not None
    ensure(full or (stored and previous is None), "provide both transcript suites")
    queries = []
    panels = []
    group_stats = []
    stats = {"version": VERSION, "stages": {}}
    for stage in STAGES:
        scope_map = membership(root, stage)
        queried = list(scope_map.values())
        exact = trial_rows(root, stage, previous[stage], current[stage], scope_map) if full else None
        votes = compare_votes(root, stage, scope_map, exact)
        if not full:
            votes = use_counts((r for r in tab(stored, "panels") if r["stage"] == stage), votes)
        queries.extend(queried)
        panels.extend(votes)
        stats["stages"][stage] = dict(
            tests=len(queried),
            scope=Counter(r["added"] or "same" for r in queried),
            **transitions(votes),
        )
        by_group = defaultdict(list)
        for row in votes:
            by_group[tuple(row[k] for k in ("peer", "policy", "profile", "side", "added"))].append(row)
        for (peer, policy, profile, side, added), group in sorted(by_group.items()):
            group_stats.append(
                dict(
                    stage=stage,
                    peer=peer,
                    policy=policy,
                    profile=profile,
                    side=side,
                    added=added,
                    **transitions(group),
                )
            )
    candidates, triggers = decision_table(root)
    cases, controls = exterior_deltas(root)
    stats.update(
        total=transitions(panels),
        tests=len(queries),
        different_scope=sum(bool(r["added"]) for r in queries),
        candidates=len(candidates),
        changed_stages=triggers,
        changed_candidates=[r["node"] for r in candidates if r["changed"]],
        near={
            "contexts": len(cases),
            "different_scope": sum(r["prior"] != r["current"] for r in cases),
            "changed_main": sum(r["old_main"] != r["new_main"] for r in cases),
            "changed_categories": sum(bool(r["changed"]) for r in cases),
            "control_rows": len(controls),
            "different_controls": sum(r["different"] for r in controls),
            "changed_controls": sum(bool(r["changed"]) for r in controls),
        },
    )
    return {
        "queries": queries,
        "panels": panels,
        "candidates": candidates,
        "contexts": cases,
        "controls": controls,
        "summary.json": dump(stats),
        "breakdown.tsv": tsv(group_stats),
    }
