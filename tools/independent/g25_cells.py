"""Check G25 raw count algebra and votes against earlier released transcripts.

Run after g25_members.py --verify. The independent C++ recount is separate.
Only public records and the three trial folders are read.
"""

import argparse
import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g24_votes import (
    ALL,
    CELL,
    F,
    R,
    U,
    check,
    combine,
    compare,
    contracted_trees,
    group,
    index,
    match_g11,
    records,
    scopes,
    sizes,
    summarize,
    support,
)
from g25_members import COLS, SOURCES


def manifest(root, study, folder):
    meta = json.loads((folder / "trials.json").read_text())
    check(
        meta["inputs"]
        == hashlib.sha256(
            (root / "study" / study / "inputs/manifest.json").read_bytes()
        ).hexdigest(),
        ("input checksum", study),
    )
    active = {}
    for r in meta["trials"]:
        k = group(r)
        if k not in ALL or r["profile"] != "main":
            check(study != "g25", "unexpected treatment")
            continue
        key = k, r["side"]
        check(
            key not in active
            and len(set(r["tests"])) == len(r["tests"])
            and len(set(r["loci"])) == len(r["loci"]),
            ("duplicate trial", key),
        )
        active[key] = r
    return active, meta["panels"]


def columns(t):
    return ("left", "right") if t["side"] == "pair" else (t["side"],)


def geometry(t):
    step = len(columns(t)) * CELL.size
    stride = len(t["tests"]) * step
    check(stride * len(t["loci"]) == t["bytes"], "trial size")
    return stride, step, {u: i * step for i, u in enumerate(t["tests"])}


def acquire(folder, t):
    data = bytearray(t["bytes"])
    with gzip.open(folder / t["file"], "rb") as f:
        view = memoryview(data)
        for pos in range(0, len(view), 1 << 20):
            page = view[pos : pos + (1 << 20)]
            check(f.readinto(page) == len(page), "short transcript")
        check(
            not f.read(1) and hashlib.sha256(view).hexdigest() == t["sha256"],
            "trial digest",
        )
    return data


def base_comparison(t, buf, source, old, questions):
    width, step, offset = geometry(t)
    old_width, old_step, old_offset = geometry(old)
    check(
        step == old_step and columns(t) == columns(old) and t["loci"] == old["loci"],
        "source alignment",
    )
    pairs = [(offset[q["base"]], old_offset[q["test"]]) for q in questions]
    checked = hashlib.sha256()
    with gzip.open(source / old["file"], "rb") as f:
        for j in range(len(t["loci"])):
            b = f.read(old_width)
            checked.update(b)
            start = width * j
            for here, there in pairs:
                if buf[start + here : start + here + step] != b[there : there + step]:
                    raise ValueError(
                        ("changed base counts", old["file"], j, here, there)
                    )
        check(
            not f.read(1) and checked.hexdigest() == old["sha256"],
            "original transcript digest",
        )
    return len(pairs) * len(t["loci"]) * len(columns(t))


def component(views, dmeta, counts):
    # The four integer vectors are intersection, A only, B only and neither.
    # Index 0 is the number of donors, indices 1..4 are the four resolutions.
    base, a, b, common, fresh_a, fresh_b = views
    d, da, db, overlap, extra = dmeta
    max_sizes = (overlap, da - overlap, db - overlap, extra)
    check(sum(max_sizes) == d and min(max_sizes) >= 0, "structural D partition")
    views = {
        k: []
        for k in (
            "only_a",
            "only_b",
            "rest",
            "base_on_a",
            "base_on_b",
            "base_shared",
            "a_shared",
            "b_shared",
        )
    }
    zero = (0,) * 8
    common_n = 0
    for f, x, y, m, u, v in zip(base, a, b, common, fresh_a, fresh_b, strict=True):
        if not f[:3] == x[:3] == y[:3] == m[:3] == u[:3] == v[:3]:
            raise ValueError("inner regions depend on D")
        h = f[0] * f[1] * f[2]
        if da and x != u or db and y != v:
            raise ValueError("nonempty nearest changed during fresh search")
        if any(u[j] > f[j] or v[j] > f[j] for j in range(3, 8)):
            raise ValueError("fresh D not contained within original D")
        ab = m[3:]
        ax = tuple(x[j] - m[j] for j in range(3, 8))
        by = tuple(y[j] - m[j] for j in range(3, 8))
        rest = tuple(f[j] - x[j] - y[j] + m[j] for j in range(3, 8))
        for z, cap in zip((ab, ax, by, rest), max_sizes):
            if min(z) < 0 or z[0] > cap or sum(z[1:]) != h * z[0]:
                raise ValueError(("invalid D contribution", z, cap, h))
        # Addition must hold for donor numbers and all four directions.
        if any(
            sum(grouped) != f[j] for j, grouped in enumerate(zip(ab, ax, by, rest), 3)
        ):
            raise ValueError("component sum")
        for name, part in (("only_a", ax), ("only_b", by), ("rest", rest)):
            views[name].append((*f[:3], *part))
        complete = h and x[3] and y[3]
        common_n += int(bool(complete))
        views["base_on_a"].append(f if h and x[3] else zero)
        views["base_on_b"].append(f if h and y[3] else zero)
        views["base_shared"].append(f if complete else zero)
        views["a_shared"].append(x if complete else zero)
        views["b_shared"].append(y if complete else zero)
    counts["partition_loci"] += len(base)
    counts["common_loci"] += common_n
    counts["contexts_with_common"] += bool(common_n)
    results = {name: summarize(values) for name, values in views.items()}
    # Keep half assignment by raw position. Restricted views report loci after masking.
    for name, summary in results.items():
        if name not in ("only_a", "only_b", "rest"):
            summary["loci"] = summary["usable"]
    return results


def audit(root, folders):
    source = root / "study/g25/inputs"
    trials = {}
    panels = {}
    for stage, path in folders.items():
        trials[stage], panels[stage] = manifest(root, stage, path)
    check(panels["g25"] == panels["g24"] == panels["g23"], "panel provenance")
    contexts = index(records(source, "contexts"), *SOURCES)
    tests = index(records(source, "comparisons"), "test")
    expected = {
        (k, side)
        for k in ALL
        for side in (
            ["left"] if k == F else ["pair"] if k in (U, R) else ["left", "right"]
        )
    }
    check(trials["g25"].keys() == expected, "incomplete panels")
    evidence = {}
    diagnostic = {}
    counts = Counter()
    for key, t in trials["g25"].items():
        k, _ = key
        check(
            set(t["tests"]) == {u for u, r in tests.items() if group(r) == k},
            "query list",
        )
        data = acquire(folders["g25"], t)
        cases = {q: r for q, r in contexts.items() if group(r) == k}
        width, _, offsets = geometry(t)
        for origin in ("g23", "g24"):
            rows = [r for r in cases.values() if r["origin"] == origin]
            if rows:
                counts["baseline_" + origin] += base_comparison(
                    t, data, folders[origin], trials[origin][key], rows
                )

        @lru_cache(maxsize=80)
        def cells(uid, sidepos, indices=offsets, columns=width, buffer=data):
            start = indices[uid] + CELL.size * sidepos
            return [
                CELL.unpack_from(buffer, j) for j in range(start, len(buffer), columns)
            ]

        for num, side in enumerate(columns(t)):
            for uid in t["tests"]:
                obs = cells(uid, num)
                cap = sizes(tests[uid])
                check(
                    all(
                        x <= cap[0] and z <= cap[1] and y <= cap[2] and d <= cap[3]
                        for x, z, y, d, *_ in obs
                    ),
                    ("more observations than registered", uid, side),
                )
                if num == 1:
                    check(
                        all(
                            a[:4] == b[:4]
                            for a, b in zip(obs, cells(uid, 0), strict=True)
                        ),
                        "pair denominators",
                    )
                stats = summarize(obs)
                evidence[uid, side] = stats
                counts["votes"] += 1
                counts["cells"] += len(obs)
                counts["usable"] += stats["usable"]
            for context, r in cases.items():
                inputs = [cells(r[f], num) for f in COLS]
                dmeta = [int(r[f]) for f in ("d", "da", "db", "overlap", "remaining")]
                diagnostic[context, side] = component(inputs, dmeta, counts)
        cells.cache_clear()
        del data, cells, inputs
        print(t["file"], len(t["tests"]), len(cases), flush=True)
    print(json.dumps(dict(counts), sort_keys=True), flush=True)
    return contexts, tests, evidence, diagnostic, counts


def verify_contexts(folder, contexts, tests, evidence, diagnostic):
    checked = set()
    for r in records(folder, "evidence"):
        key = r["test"], r["side"]
        check(key not in checked, ("duplicate vote", key))
        checked.add(key)
        compare(r, dict(evidence[key], test=key[0], profile="main", side=key[1]), key)
    check(checked == set(evidence), "missing votes")
    views = index(records(folder, "contexts"), *SOURCES)
    check(set(views) == set(contexts), "context coverage")
    # Check the correspondence of assigned context IDs to the actual six ordered
    # sets, including aliases. No opaque context ID is used to infer a grouping.
    by_signature = {}
    reverse = {}
    controls = {}
    computed = {}
    for key, r in contexts.items():
        result = views[key]
        tag = result["context"]
        signature = tuple(r[f] for f in COLS)
        check(
            by_signature.setdefault(signature, tag) == tag
            and reverse.setdefault(tag, signature) == signature,
            ("inconsistent context identity", key),
        )
        sides = ["left"] if group(r) == F else ["left", "right"]
        d, a, b, i = [int(r[k]) for k in ("d", "da", "db", "overlap")]
        expected = {k: r[k] for k in (*SOURCES, "peer", "policy", "shape")}
        expected.update(context=tag, contrast=int(0 < a < d or 0 < b < d))

        def primary(field, column="vote", r=r, sides=sides):
            t = r[field]
            if not int(tests[t]["d"]):
                return "unavailable"
            return support([evidence[t, side][column] for side in sides])

        for field in COLS:
            expected[field] = primary(field)
        capacities = {"only_a": a - i, "only_b": b - i, "rest": d - a - b + i}
        for field in diagnostic[key, "left"]:
            votes = []
            for side in sides:
                detail = diagnostic[key, side][field]
                identifier = (tag, side, field)
                check(
                    controls.setdefault(identifier, detail) == detail,
                    ("controls depend on alias", key, field),
                )
                votes.append(detail["vote"])
            expected[field] = (
                support(votes) if capacities.get(field, 1) else "unavailable"
            )
        expected["main"] = combine((expected["a"], expected["b"]))
        expected["first"] = combine((primary("a", "half0"), primary("b", "half0")))
        expected["second"] = combine((primary("a", "half1"), primary("b", "half1")))
        expected["fresh"] = combine((expected["fresh_a"], expected["fresh_b"]))
        expected["common_loci"] = combine((expected["a_shared"], expected["b_shared"]))
        compare(result, expected, key)
        computed[key] = expected
    print("controls", len(controls), "distinct contexts", len(reverse))
    for r in records(folder, "controls"):
        k = (r["context"], r["side"], r["view"])
        compare(r, dict(controls.pop(k), context=k[0], side=k[1], view=k[2]), k)
    check(not controls, "missing diagnostic summaries")
    return computed


def verify_decisions(root, folder, computed):
    prev = index(records(root / "study/g24/results", "decisions"), "node")
    saved = index(records(folder, "decisions"), "node")
    disputed = index(records(folder, "disputed"), "node")
    g, _, stable, *_ = scopes.inputs(root)
    links = match_g11(root, g, stable)
    by_node = defaultdict(list)
    for r in computed.values():
        by_node[r["node"]].append(r)
    expected = {}
    for k, p in prev.items():
        cases = by_node.get(k, [])
        check(
            p["id"] == stable[k]
            and (p["g11"], p["g11_pass"]) == links.get(k, ("", "")),
            ("prior identity", k),
        )
        working = p["working"] == "1"
        strict = p["strict"] == "1"
        # Apply acceptance directly to every near side, independently of the
        # published tally and any fresh search, diagnostic or half results.
        votes = [r[field] for r in cases for field in ("a", "b")]
        keep = working and "counter" not in votes
        retain = strict and all(v == "supports" for v in votes)
        check(not retain or keep, ("layer order", k))
        states = Counter(r["main"] for r in cases)

        def aggregate(field, cases=cases):
            return combine(r[field] for r in cases) if cases else "not_tested"

        n = len(cases)
        changed = sum(r["contrast"] for r in cases)
        contrast = (
            "not_tested"
            if not n
            else "none"
            if not changed
            else "every"
            if changed == n
            else "some"
        )
        half = (
            int(all(r["first"] == r["second"] == "supports" for r in cases))
            if cases
            else ""
        )
        old = sum(r["origin"] == "g23" for r in cases)
        row = {
            "node": k,
            "id": p["id"],
            "kew_cross": int(p["kew"] == "crossed"),
            "other_cross": int(p["other_cross"]),
            "g24_working": int(working),
            "g24_strict": int(strict),
            "g11": p["g11"],
            "g11_pass": p["g11_pass"],
            "g23": old,
            "g24": n - old,
            "contexts": n,
            "distinct": len({r["context"] for r in cases}),
            "changed": changed,
            "contrast": contrast,
            "main": aggregate("main"),
            "support": states["supports"],
            "counter": states["counter"],
            "missing": states["unavailable"],
            "few": states["insufficient"],
            "mixed": states["open"],
            "fresh": aggregate("fresh"),
            "joint": aggregate("common_loci"),
            "halves": half,
            "working": int(keep),
            "strict": int(retain),
        }
        compare(saved.pop(k), row, k)
        if cases:
            compare(disputed.pop(k), row, k)
        expected[k] = row
    check(not disputed and not saved, "unused decisions")
    print(
        "layers",
        sum(r["working"] for r in expected.values()),
        sum(r["strict"] for r in expected.values()),
    )
    projected = {k: dict(r, kew=prev[k]["kew"]) for k, r in expected.items()}
    treatments = contracted_trees(folder, g, stable, projected)
    for key, stats in treatments.items():
        stats["direct"] = sum(r[key] and bool(r["contexts"]) for r in expected.values())
    return expected, treatments


def verify_release(root, folder, computed, tests, counts, decisions, treatments):
    cohorts = {}
    earlier = records(root / "study/g23/results", "decisions")
    old = {r["node"] for r in earlier if r["challenged"] == r["crossed"] == "1"}
    kew = {k for k, r in decisions.items() if r["g24_strict"] and r["kew_cross"]}
    for label, ids in (("g23", old), ("g24", kew)):
        rows = [decisions[k] for k in ids]
        halves = [r for r in rows if r["strict"] and r["halves"]]
        cohorts[label] = {
            "n": len(rows),
            "working": sum(r["working"] for r in rows),
            "strict": sum(r["strict"] for r in rows),
            "strict_halves": len(halves),
            "strict_g11_halves": sum(r["g11_pass"] == "1" for r in halves),
            "main": Counter(r["main"] for r in rows),
        }
        print(
            label,
            "cohort",
            len(rows),
            "retained with both halves and G11",
            sorted(r["node"] for r in halves if r["g11_pass"] == "1"),
        )
    summary = {
        "version": "g20261227.25",
        "terminals": scopes.N,
        "contexts": len(computed),
        "unique_scopes": len({r["context"] for r in computed.values()}),
        "queries": len(tests),
        "records": counts["cells"],
        "usable": counts["usable"],
        "directions": Counter(r["main"] for r in computed.values()),
        "by_clade": Counter(r["main"] for r in decisions.values() if r["contexts"]),
        "treatments": treatments,
        "cohorts": cohorts,
    }
    check(
        json.loads((folder / "summary.json").read_text()) == summary,
        ("summary", summary),
    )
    ledger = json.loads((folder / "manifest.json").read_text())
    fields = {
        "evidence",
        "controls",
        "contexts",
        "decisions",
        "disputed",
        "strict",
        "working",
    }
    check(
        set(ledger)
        == {k + ".tsv.gz" for k in fields}
        | {"strict.nwk", "working.nwk", "summary.json"},
        "release files",
    )
    for file, meta in ledger.items():
        data = (folder / file).read_bytes()
        if file.endswith(".gz"):
            data = gzip.decompress(data)
        check(
            meta == {"bytes": len(data), "sha256": scopes.sha(data)},
            ("release integrity", file),
        )
    print(
        "All G25 cell identities, controls, classifications, contracted trees and summaries agree."
    )


def main(a):
    folders = {"g23": a.g23, "g24": a.g24, "g25": a.trials}
    folder = a.root / "study/g25/results"
    contexts, tests, evidence, diagnostic, counts = audit(a.root, folders)
    computed = verify_contexts(folder, contexts, tests, evidence, diagnostic)
    decisions, treatments = verify_decisions(a.root, folder, computed)
    verify_release(a.root, folder, computed, tests, counts, decisions, treatments)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--g23", type=Path, required=True)
    p.add_argument("--g24", type=Path, required=True)
    p.add_argument("--trials", type=Path, required=True)
    main(p.parse_args())
