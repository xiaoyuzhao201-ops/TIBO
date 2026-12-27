"""Audit projected regions, transcript denominators, cross-study reuse and G24 decisions.

Run from the root with Python 3.11+ and sibling files g24_members.py and votes.py.
The transcripts must be generated separately. Only public numeric inputs are used.
    python3 -IB tools/independent/g24_votes.py --trials <G24> --previous <G23>
"""

import argparse
import gzip
import json
import math
import re
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import g24_members as scopes
from votes import check, tab, verdict

F = ("kew4", "all")
U = ("nuclear", "same_unit")
R = ("nuclear", "literal_runs")
ALL = (F, U, R, ("chen", "same_unit"), ("onekp", "same_unit"))
MODES = ("main", "raw_mask", "raw")
CELL = struct.Struct("<4H4Q")
N = scopes.N
ARMS = "xzyd"


def records(folder, name):
    return tab(folder / (name + ".tsv.gz"))


def index(rows, *fields):
    out = {}
    for row in rows:
        key = tuple(row[k] for k in fields)
        if len(key) == 1:
            key = key[0]
        check(key not in out, ("duplicate", key))
        out[key] = row
    return out


def group(r):
    return r["peer"], r["policy"]


def sizes(row):
    return tuple(int(row[k]) for k in ARMS)


def bitmask(xs):
    # Low bit zero is unused. Terminal ordinals are positive on every panel.
    b = bytearray(N // 8 + 1)
    for x in xs:
        b[x // 8] |= 1 << (x % 8)
    return int.from_bytes(b, "little")


def registration(old, new):
    expected = defaultdict(dict)
    for r in records(old, "matching"):
        if group(r) not in ALL:
            continue
        i = int(r["left"])
        check(1 <= i <= N and i not in expected[group(r)], "repeated link")
        expected[group(r)][i] = (int(r["right"]), r["peer_sample"])
    expected[F] = {i: (i, f"k4-s{i:05d}") for i in range(1, N + 1)}
    check(
        tuple(len(expected[k]) for k in ALL) == (20475, 8123, 7272, 56, 383),
        "registration counts",
    )
    check(expected[R].items() <= expected[U].items(), "nested runs")
    for links in expected.values():
        check(
            all(len({v[j] for v in links.values()}) == len(links) for j in range(2)),
            "many to one",
        )
    check(
        index(records(new, "matching"), "peer", "policy", "left")
        == {
            (*k, str(i)): {
                "peer": k[0],
                "policy": k[1],
                "left": str(i),
                "right": str(j),
                "peer_sample": s,
            }
            for k in (F, U, R)
            for i, (j, s) in expected[k].items()
        },
        "G24 links",
    )
    return {k: {i: j for i, (j, s) in links.items()} for k, links in expected.items()}


def prior_matrix(old):
    entries = index(records(old, "comparisons"), "test")
    prior = defaultdict(list)
    for m in records(old, "matrix"):
        t = m["test"]
        r = entries.pop(t)
        if group(r) in ALL and not m["exclude"]:
            prior[group(r), m["x"], m["z"], m["y"]].append(t)
    check(not entries, "unused G23 entry")
    return prior


def project(root, reg, old, new):
    g, kew, stable, keys, _ = scopes.inputs(root)
    prior = prior_matrix(old)
    local = index(records(new, "census"), "node")
    adversaries = index(records(new, "crossings"), "node", "branch")
    projections = index(records(new, "projections"), "node", "branch", "peer", "policy")
    comparisons = index(records(new, "comparisons"), "test")
    matrix = index(records(new, "matrix"), "test")
    queries = {}
    priors = {}
    dedup = {}
    cross = defaultdict(dict)
    missing = {k: Counter() for k in ALL}
    for node in keys:
        branch, pairs = scopes.inspect(g, kew, stable, node)
        src = local.pop(node)
        check(
            src["id"] == stable[node]
            and int(src["size"]) == branch["members"]
            and src["shared"] == branch["same"]
            and src["status"] == ("crossed" if pairs else "shared")
            and int(src["rivals"]) == len(pairs),
            ("Kew census", node),
        )
        if not pairs:
            continue
        A = set(g.members[node])
        for expected in pairs:
            b = expected["branch"]
            p = node, b
            entry = adversaries.pop(p)
            check(all(str(expected[k]) == v for k, v in entry.items()), ("crossing", p))
            B = set(kew.members[b])
            parts = A & B, A - B, B - A
            for k in ALL:
                s = projections.pop((*p, *k))
                groups = tuple(sorted(arm & reg[k].keys()) for arm in parts)
                n = tuple(map(len, groups))
                n = (*n, len(reg[k]) - sum(n))
                absent = "".join(i for i, j in zip(ARMS, n) if not j)
                missing[k][absent or "comparable"] += 1
                check(
                    n == sizes(s) and absent == s["missing"] and bool(s["test"]) == (not absent),
                    ("projection", p, k, n, absent),
                )
                if absent:
                    continue
                t = s["test"]
                cross[p][k] = t
                strings = tuple(map(scopes.numbers, groups))
                identity = k, *strings
                check(
                    dedup.setdefault(identity, t) == t,
                    "same comparison assigned different tests",
                )
                if t in queries:
                    continue
                c = comparisons.pop(t)
                check(
                    group(c) == k
                    and sizes(c) == n
                    and int(c["n"]) == sum(n)
                    and c["signature"] == scopes.signature(*groups),
                    ("test", t),
                )
                m = matrix.pop(t)
                check(
                    not m["exclude"] and tuple(m[a] for a in "xzy") == strings,
                    ("test matrix", t),
                )
                x, z, y = map(bitmask, groups)
                d = bitmask(reg[k]) ^ (x | z | y)
                check(tuple(map(int.bit_count, (x, z, y, d))) == n, ("partition", t))
                queries[t] = (k, (x, z, y, d))
                prior_ids = sorted(prior.get(identity, []))
                check(
                    sorted(c["prior"].split(",")) == prior_ids if c["prior"] else not prior_ids,
                    ("prior links", t, prior_ids),
                )
                if prior_ids:
                    priors[t] = prior_ids
    check(
        not any((local, adversaries, projections, comparisons, matrix)) and len(queries) == len(dedup),
        "unvisited or aliased inputs",
    )
    check(
        all(F in x and (R not in x or U in x) for x in cross.values()),
        "nested projections",
    )
    for k in ALL:
        valid = [tests[k] for tests in cross.values() if k in tests]
        print(
            *k,
            dict(missing[k]),
            "distinct",
            len(set(valid)),
            "same G23",
            sum(t in priors for t in set(valid)),
            "G23 links",
            sum(len(priors.get(t, ())) for t in set(valid)),
        )
    return queries, priors, cross, g, kew, stable, set(keys)


def load_ledger(folder, source, current):
    data = json.loads((folder / "trials.json").read_text())
    man = (source / "manifest.json").read_bytes()
    check(data["inputs"] == scopes.sha(man), "transcript input digest")
    for name, meta in json.loads(man).items():
        buf = (source / name).read_bytes()
        if current:
            buf = gzip.decompress(buf)
            check(len(buf) == meta["bytes"], "G24 input size")
        else:
            check(
                gzip.decompress(buf).count(b"\n") == meta["count"] + 1,
                "G23 input count",
            )
        check(scopes.sha(buf) == meta["sha256"], ("study input digest", source, name))
    keyset = {(k, mode) for k in (U, R) for mode in MODES}
    if current:
        keyset.add((F, "main"))
    trials = {}
    for t in data["trials"]:
        k, m = group(t), t["profile"]
        if not current and k not in (U, R):
            continue
        check(
            (k, m) in keyset and t["side"] == ("left" if k == F else "pair"),
            "trial profile",
        )
        keyset.remove((k, m))
        check(len(set(t["tests"])) == len(t["tests"]), "duplicated transcript key")
        trials[k, m] = t
    check(not keyset, "missing profiles")
    return data["panels"], trials


def observation_masks(directory, panels, reg):
    # Recover visibility directly from numeric tree leaves, independently of
    # the reported region counts. This step does not infer quartet directions.
    manifest = []
    ids = {}
    for src in ("loci", "z24-loci", "z24-raw"):
        folder = directory / src
        path = folder / "topologies.tsv.gz"
        check(scopes.sha(path.read_bytes()) == panels[src], ("panel digest", src))
        meta = list(tab(folder / "manifest.tsv"))
        if not manifest:
            manifest = [r["locus"] for r in meta]
        check(len(set(manifest)) == len(manifest) == 353, "locus names")
        masks = defaultdict(list)
        with gzip.open(path, "rb") as stream:
            check(stream.readline() == b"locus\ttree\n", "topology columns")
            for name, row, line in zip(manifest, meta, stream, strict=True):
                key, tree = line.split(b"\t")
                check(key.decode("ascii") == name == row["locus"], "locus ordering")
                check(re.fullmatch(rb"[0-9(),]+;\s*", tree), "non-numeric leaf")
                sample = list(map(int, re.findall(rb"\d+", tree)))
                seen = set(sample)
                check(
                    len(sample) == len(seen) == int(row["tips"]) and min(seen) > 0,
                    "tree leaves",
                )
                if src == "loci":
                    masks[F].append(bitmask(i for i in seen if i <= N))
                else:
                    for k in (U, R):
                        masks[k].append(bitmask(i for i, j in reg[k].items() if j in seen))
        ids[src] = masks
    out = {(F, "main"): ids["loci"][F]}
    for k in (U, R):
        for mode in MODES:
            masks = []
            for a, b, c in zip(out[F, "main"], ids["z24-loci"][k], ids["z24-raw"][k], strict=True):
                masks.append(a & {"main": b, "raw_mask": b & c, "raw": c}[mode])
            out[k, mode] = masks
    return manifest, out


def transcript(folder, t, loci):
    data = gzip.decompress((folder / t["file"]).read_bytes())
    width = CELL.size * len(t["tests"]) * (2 if t["side"] == "pair" else 1)
    check(
        t["loci"] == loci and width * len(loci) == len(data) == t["bytes"],
        "transcript dimensions",
    )
    check(scopes.sha(data) == t["sha256"], "transcript checksum")
    return data, width


def support(v):
    if {"xy", "yz"}.intersection(v):
        return "counter"
    if set(v) == {"xz"}:
        return "supports"
    if {"missing", "single"}.intersection(v):
        return "insufficient"
    return "unresolved"


def summarize(observed):
    halves = [[], []]
    for place, cell in enumerate(observed):
        n = math.prod(cell[:4])
        check(n == sum(cell[4:]), "opportunities")
        if n:
            halves[place % 2].append((n, *cell[4:]))
    full = halves[0] + halves[1]
    values = {
        "loci": len(observed),
        "usable": len(full),
        "n0": len(halves[0]),
        "n1": len(halves[1]),
        "vote": verdict(full),
        "half0": verdict(halves[0]),
        "half1": verdict(halves[1]),
    }
    for j, name in enumerate(("xz", "xy", "yz", "unresolved"), 1):
        ratios = [r[j] / r[0] for r in full]
        values[name] = math.fsum(ratios) / len(full) if full else ""
        values["count_" + name] = sum(r[j] for r in full)
        if j < 4:
            if len(full) < 2:
                values["min_" + name] = ""
            else:
                ratios.remove(max(ratios))
                values["min_" + name] = math.fsum(ratios) / len(ratios)
    return values


def verify_cells(directory, reg, old, new, queries, priors, current, previous):
    panels, trials = load_ledger(current, new, True)
    old_panels, prior_trials = load_ledger(previous, old, False)
    check(panels == old_panels, "different source panels")
    loci, visible = observation_masks(directory, panels, reg)
    evidence = {}
    results = {}
    count = Counter()
    for (k, m), trial in trials.items():
        check(
            set(trial["tests"]) == {i for i, (g, _) in queries.items() if g == k},
            "query coverage",
        )
        data, width = transcript(current, trial, loci)
        sides = ["left"] if k == F else ["left", "right"]
        stride = CELL.size * len(sides)
        if k != F:
            earlier = prior_trials[k, m]
            old_data, old_width = transcript(previous, earlier, loci)
            old_offset = {u: stride * j for j, u in enumerate(earlier["tests"])}
        for j, t in enumerate(trial["tests"]):
            areas = queries[t][1]
            expected = [tuple((a & mask).bit_count() for a in areas) for mask in visible[k, m]]
            by_side = []
            for side_pos, side in enumerate(sides):
                offset = j * stride + side_pos * CELL.size
                obs = [CELL.unpack_from(data, offset + width * l) for l in range(len(loci))]
                check([cell[:4] for cell in obs] == expected, ("visibility", t, m, side))
                summary = summarize(obs)
                evidence[t, m, side] = summary
                by_side.append(summary)
                for u in priors.get(t, ()):
                    offset = old_offset[u] + side_pos * CELL.size
                    check(
                        all(
                            cell == CELL.unpack_from(old_data, offset + old_width * l)
                            for l, cell in enumerate(obs)
                        ),
                        ("reused G23 cells", t, u, m, side),
                    )
                    count["G23 cells"] += len(loci)
                    count["G23 usable"] += summary["usable"]
                count["votes"] += 1
                count["cells"] += len(loci)
                count["usable"] += summary["usable"]
            results[t, m] = tuple(
                support([row[kind] for row in by_side]) for kind in ("vote", "half0", "half1")
            )
        print(*k, m, dict(Counter(results[t, m][0] for t in trial["tests"])))
        if k != F:
            del old_data
        del data
    print("transcripts", dict(count))
    return evidence, results


def compare(saved, actual, key):
    check(saved.keys() == actual.keys(), ("columns", key, saved.keys() ^ actual.keys()))
    for k, v in actual.items():
        if isinstance(v, float):
            match = saved[k] and abs(v - float(saved[k])) < 1e-14
        else:
            match = str(v) == saved[k]
        check(match, (key, k, saved[k], v))


def compare_trials(folder, queries, priors, evidence, results):
    saved = index(records(folder, "evidence"), "test", "profile", "side")
    for key, row in evidence.items():
        t, m, s = key
        compare(saved.pop(key), dict(row, test=t, profile=m, side=s), key)
    check(not saved, "unexpected evidence")
    saved = index(records(folder, "comparisons"), "test", "profile")
    for key, (v, h1, h2) in results.items():
        t, m = key
        a = evidence[t, m, "left"]
        b = evidence.get((t, m, "right"), {})
        k = queries[t][0]
        prior = saved[key]["prior"]
        check(
            sorted(prior.split(",")) == priors[t] if t in priors else not prior,
            ("prior records", key),
        )
        expected = {
            "test": t,
            "peer": k[0],
            "policy": k[1],
            "profile": m,
            "prior": prior,
            "a": a["vote"],
            "b": b.get("vote", ""),
            "a_loci": a["usable"],
            "b_loci": b.get("usable", ""),
            "verdict": v,
            "first": h1,
            "second": h2,
        }
        compare(saved.pop(key), expected, key)
    check(not saved, "unexpected comparisons")


def combine(items):
    votes = set(items)
    if "counter" in votes:
        return "counter"
    if votes == {"supports"}:
        return "supports"
    if not votes or "unavailable" in votes:
        return "unavailable"
    if "insufficient" in votes:
        return "insufficient"
    return "open"


LABELS = ("full", "unit", "runs", "chen", "onekp")


def comparisons(cross, results, folder):
    saved = index(records(folder, "checks"), "node", "branch")
    rows = defaultdict(list)
    for key, ids in cross.items():
        node, b = key
        expected = {label: ids.get(k, "") for k, label in zip(ALL, LABELS)}
        expected.update(node=node, branch=b)
        # Unprojectable registries do not individually veto a test. A missing
        # auxiliary comparison means *no* registry provided four regions.
        for field, mode, h in [
            ("main", "main", 0),
            ("first", "main", 1),
            ("second", "main", 2),
            ("raw_mask", "raw_mask", 0),
            ("raw", "raw", 0),
        ]:
            primary = results[ids[F], "main"][h]
            secondary = combine(results[t, mode][h] for k, t in ids.items() if k != F)
            if field == "main":
                expected.update(full_verdict=primary, paired_verdict=secondary)
            expected[field] = combine((primary, secondary))
        compare(saved.pop(key), expected, key)
        rows[node].append(expected)
    check(not saved, "unexpected crossing")
    return rows


def match_g11(root, g, stable):
    folder = root / "study/g11"
    prior = scopes.Tree(
        (r["node"], r["parent"], int(r["sample"][4:]) if r["sample"] else 0)
        for r in records(folder, "tree")
    )
    idx = {g.members[k]: k for k in g.internals if k != g.root}
    decisions = index(records(folder, "decisions"), "node")
    linked = {}
    for j in prior.internals:
        if j == prior.root:
            continue
        r = decisions.pop(j)
        k = idx.get(prior.members[j], "")
        check(
            r["previous"] == k and int(r["samples"]) == len(prior.members[j]),
            ("G11 match", j),
        )
        if k:
            check(stable[k] == r["id"], ("G11 identity", j))
            linked[k] = j, r["locus_review"]
    check(not decisions, "unexpected G11 row")
    return linked


def decisions(root, folder, rows, g, kew, stable, eligible):
    prior = index(records(root / "study/g23/results", "decisions"), "node")
    saved = index(records(folder, "decisions"), "node")
    g11 = match_g11(root, g, stable)
    direct = {kew.members[k]: k for k in kew.internals}
    out = {}
    for k in g.internals:
        if k == g.root:
            continue
        p = prior.pop(k)
        pairs = rows.get(k, [])
        nr = len(pairs)
        shared = direct.get(g.members[k], "") if k in eligible else ""
        status = "outside" if k not in eligible else "shared" if shared else "crossed"
        check(bool(nr) == (status == "crossed") and stable[k] == p["id"], ("scope", k))
        before = p["working"] == "1"
        strict = p["challenged"] == "1"
        has_counter = any("counter" in (r["full_verdict"], r["paired_verdict"]) for r in pairs)
        all_supported = bool(nr) and all(
            r["full_verdict"] == r["paired_verdict"] == "supports"
            and any(r[label] for label in LABELS[1:])
            for r in pairs
        )
        keep = before and not has_counter
        strong = strict and (bool(shared) or all_supported)
        check(
            (not strong or keep) and (not keep or k in eligible),
            ("layer implication", k),
        )
        counts = Counter(r["main"] for r in pairs)
        projected = sum(any(r[x] for x in LABELS[1:]) for r in pairs)
        runs = sum(bool(r["runs"]) for r in pairs)
        both_halves = bool(pairs) and all(r["first"] == r["second"] == "supports" for r in pairs)
        modes = {m: combine(r[m] for r in pairs) if pairs else "not_tested" for m in MODES}
        check(
            has_counter == (modes["main"] == "counter")
            and all_supported == (modes["main"] == "supports"),
            ("decision does not follow evidence", k),
        )
        if k not in eligible:
            reason = "outside"
        elif not before:
            reason = "previous_counter"
        elif shared:
            reason = "shared"
        elif has_counter:
            reason = "kew_challenge_counter"
        elif all_supported:
            reason = "all_supported"
        elif projected < nr:
            reason = "projection_gap"
        else:
            reason = "inconclusive"
        match, passed = g11.get(k, ("", ""))
        expected = dict(
            node=k,
            id=stable[k],
            kew=status,
            kew_shared=shared,
            g23_working=int(before),
            g23_strict=int(strict),
            other_cross=int(p["crossed"]),
            rivals=nr,
            projected=projected,
            runs=runs,
            all_runs=int(0 < nr == runs),
            full_support=sum(r["full_verdict"] == "supports" for r in pairs),
            full_counter=sum(r["full_verdict"] == "counter" for r in pairs),
            peer_counter=sum(r["paired_verdict"] == "counter" for r in pairs),
            supports=counts["supports"],
            counter=counts["counter"],
            open=counts["open"],
            unmeasured=counts["insufficient"],
            unavailable=counts["unavailable"],
            **modes,
            halves=int(both_halves),
            g11=match,
            g11_pass=passed,
            reason=reason,
            working=int(keep),
            strict=int(strong),
        )
        compare(saved.pop(k), expected, k)
        out[k] = expected
    check(not prior and not saved, "unexpected decisions")
    print(
        "layers",
        sum(r["working"] for r in out.values()),
        sum(r["strict"] for r in out.values()),
        "Kew crossing",
        dict(Counter(r["main"] for r in out.values() if r["rivals"])),
    )
    return out


def contracted_trees(folder, g, stable, out):
    stats = {}
    for layer in ("working", "strict"):
        # Project each surviving vertex to its nearest retained ancestor.
        # Every original tip is retained and has the same numeric ID.
        selected = {k for k, row in out.items() if row[layer]}
        retained = {g.root, *g.tip, *selected}
        children = defaultdict(list)
        iterator = records(folder, layer)
        for k in g.parent:
            if k not in retained:
                continue
            p = g.parent[k]
            while p and p not in retained:
                p = g.parent[p]
            if p:
                children[p].append(k)
            expect = {
                "id": stable[k],
                "parent": stable[p] if p else "",
                "sample": stable[k] if k in g.tip else "",
                "source": k,
            }
            compare(next(iterator), expect, (layer, k))
        check(
            next(iterator, None) is None and set(children) == {g.root, *selected},
            ("tree records", layer),
        )

        def newick(k, children=children):
            return (
                stable[k]
                if k in g.tip
                else "(" + ",".join(newick(x) for x in children[k]) + ")" + stable[k]
            )

        check(
            (folder / (layer + ".nwk")).read_bytes() == (newick(g.root) + ";\n").encode("ascii"),
            ("Newick", layer),
        )
        a = {k for k in selected if out[k]["kew"] == "crossed"}
        b = {k for k in selected if out[k]["other_cross"]}
        stats[layer] = {
            "nonroot": len(selected),
            "kew_cross": len(a),
            "other_cross": len(b),
            "both": len(a & b),
            "root_fan": len(children[g.root]),
            "largest_fan": max(map(len, children.values())),
        }
    return stats


def summary(folder, cross, queries, priors, rows, out, results, evidence, trees):
    saved = json.loads((folder / "summary.json").read_text())
    active = {k: r for k, r in out.items() if r["rivals"]}
    strong = {k for k in active if out[k]["strict"]}
    halved = {k for k in strong if out[k]["halves"]}
    g11 = {k for k in strong if out[k]["g11_pass"] == "1"}
    runs = {k for k in strong if out[k]["all_runs"]}
    coverage = {
        "no_projected_rivals": sum(not r["projected"] for r in active.values()),
        "partial": sum(0 < r["projected"] < r["rivals"] for r in active.values()),
        "all_projected": sum(r["projected"] == r["rivals"] for r in active.values()),
        "all_full_support": sum(r["full_support"] == r["rivals"] for r in active.values()),
        "strict_runs": len(runs),
        "strict_halves": len(halved),
        "strict_g11": len(g11),
        "strict_both": len(halved & g11),
    }
    expected = {
        "version": "g20261227.24",
        "universe": N,
        "scope": Counter(r["kew"] for r in out.values()),
        "full_pairs": len(cross),
        "published_alternatives": len({b for _, b in cross}),
        "projections": {label: sum(k in t for t in cross.values()) for k, label in zip(ALL, LABELS)},
        "queries": {
            label: Counter(results[t, "main"][0] for t, (g, _) in queries.items() if g == k)
            for k, label in zip(ALL, LABELS)
        },
        "repeated": len(priors),
        "by_crossing": Counter(r["main"] for items in rows.values() for r in items),
        "by_candidate": Counter(r["main"] for r in active.values()),
        "reasons": Counter(r["reason"] for r in out.values()),
        "treatments": trees,
        "total_panel_loci": sum(r["loci"] for r in evidence.values()),
        "usable_panel_loci": sum(r["usable"] for r in evidence.values()),
        "coverage": coverage,
    }
    check(set(saved) == set(expected), "summary keys")
    for k, v in expected.items():
        check(saved[k] == v, ("summary field", k, v, saved[k]))
    meta = json.loads((folder / "manifest.json").read_text())
    expected_files = {
        k + ".tsv.gz" for k in ("decisions", "checks", "comparisons", "evidence", "strict", "working")
    }
    check(
        set(meta) == expected_files | {"strict.nwk", "working.nwk", "summary.json"},
        "results ledger",
    )
    for name, m in meta.items():
        buf = (folder / name).read_bytes()
        if name.endswith(".gz"):
            buf = gzip.decompress(buf)
        check(m == {"sha256": scopes.sha(buf), "bytes": len(buf)}, ("result digest", name))
    print(
        "strict Kew crossings",
        len(strong),
        "all runs",
        len(runs),
        "both halves",
        len(halved),
        "G11",
        len(g11),
        "halves and G11",
        sorted(halved & g11),
    )
    print(
        "newly removed",
        sum(r["g23_working"] and not r["working"] for r in active.values()),
        "unique reused",
        len(priors),
        "prior IDs",
        len({u for group in priors.values() for u in group}),
    )
    print("All G24 inputs, votes, decisions, summaries and contracted trees agree.")


def run(args):
    root = args.root
    old = root / "study/g23/inputs"
    new = root / "study/g24/inputs"
    folder = root / "study/g24/results"
    reg = registration(old, new)
    queries, priors, cross, g, kew, stable, keys = project(root, reg, old, new)
    evidence, results = verify_cells(
        args.trees or root / "data", reg, old, new, queries, priors, args.trials, args.previous
    )
    compare_trials(folder, queries, priors, evidence, results)
    rows = comparisons(cross, results, folder)
    out = decisions(root, folder, rows, g, kew, stable, keys)
    trees = contracted_trees(folder, g, stable, out)
    summary(folder, cross, queries, priors, rows, out, results, evidence, trees)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, help="directory with published numeric panels")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--trials", type=Path, required=True, help="G24 transcript folder")
    parser.add_argument("--previous", type=Path, required=True, help="G23 transcript folder")
    run(parser.parse_args())
