"""Read-only cross-version joins over the public registry and G27–G29 results."""

import argparse
import csv
import gzip
import io
import json
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

BASE = Path(__file__).resolve().parent
REG = "registry/inputs/"
A, B, C = "g27/g25/results/", "g28/results/", "g29/"
A1, A2 = "i10-n40169", "i10-n40515"
PAIR = {"tbm019281", "tbm009489"}
NINE = "tbgf2851e2373369dfb6796"
BLOCK = "tbg470aa561630983712b61"
FOCUS = "tbg9001cf3c9c7a34b7321b"
HISTORY = "r20261226.20"
CANONICAL = "0b752e9312ad184e970318f409e0fc588a737cf908e1d10f894318e1a9978344"
files = {}
csv.field_size_limit(2**22)


def test(ok, detail):
    if not ok:
        raise ValueError(detail)


def identity(prefix, members):
    return prefix + sha256("\0".join(sorted(members)).encode("ascii")).hexdigest()[:20]


def items(text):
    s = text.split(",")
    test(all(s) and len(set(s)) == len(s), "empty or duplicate member")
    return set(s)


def parse(raw):
    return csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t")


def raw_file(p):
    raw = gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
    files[p.as_posix()] = sha256(raw).hexdigest()
    return raw


def read(name):
    p = Path("study") / (name + ".tsv")
    if not p.exists():
        p = p.with_suffix(".tsv.gz")
    return parse(raw_file(p))


def index(rows, key="id", **match):
    out = {}
    for r in rows:
        if all(r[k] == v for k, v in match.items()):
            test(r[key] not in out, ("duplicate", key, r[key]))
            out[r[key]] = r
    return out


def tree(rows):
    # All supplied trees are parent-first. Compute leaf sets without relying
    # on tip order, displayed names, root signatures or interval numbering.
    data = index(rows)
    kids = defaultdict(list)
    for i, r in data.items():
        kids[r["parent"]].append(i)
    (root,) = kids[""]
    members = {}
    for i in reversed(data):
        sample = data[i]["sample"]
        if sample:
            test(not kids[i], ("tip", i))
            members[i] = {sample}
        else:
            test(len(kids[i]) >= 2, ("branch", i))
            members[i] = set().union(*(members[x] for x in kids[i]))
    test(len(members[root]) == sum(bool(r["sample"]) for r in data.values()), "leaf set")
    return root, members, data


def register():
    rec = index(read(REG + "records"), "record")
    anchors = {k for k, r in rec.items() if r["study"] == "kew4"}
    groups = {}
    for r in read(REG + "clades"):
        if r["id"] not in (NINE, BLOCK, FOCUS):
            continue
        numbers = items(r["records"])
        test(all(k == str(int(k)) for k in numbers), "decimal occurrences")
        x = {f"tbm{int(k):06d}" for k in numbers}
        name, views = r["id"], items(r["views"])
        test(name == identity("tbg", x) and name not in groups and x <= rec.keys(), name)
        test(("previous_strict" if name == BLOCK else "previous_joint") in views, "model")
        groups[name] = x
    units = {}
    seen = set()
    for r in read(B + "units"):
        raw = items(r["records"])
        test(
            r["unit"] == identity("tbu", raw) and r["unit"] not in seen and not units.keys() & raw,
            "unit partition",
        )
        seen.add(r["unit"])
        test((raw & anchors) == ({r["anchor"]} if r["anchor"] else set()), "anchor")
        units.update(dict.fromkeys(raw, r["unit"]))
    test(
        rec.keys() == units.keys() and {k for k, r in rec.items() if r["expanded"] != units[k]} == PAIR,
        "G27 delta",
    )
    return rec, anchors, groups, units


def branches(rec, anchors, groups, units):
    root, a, src = tree(read(A + "strict"))
    root28, b, dst = tree(read(B + "strict"))
    test(a[root] == anchors and b[root28] == set(units.values()), "tree universes")
    q = index(read(A + "decisions"), "node")
    claim = index(read(B + "claims"), "node", layer="strict")
    for n in (A1, A2):
        key = q[n]["id"]
        test(
            q[n]["strict"] == "1"
            and src[key]["source"] == n
            and key == claim[n]["target"] == identity("tbc", a[key]),
            n,
        )
    k1, k2 = q[A1]["id"], q[A2]["id"]
    pair = identity("tbu", PAIR)
    test(
        {rec[k]["previous"] for k in PAIR} == {units[k] for k in PAIR} == {pair}
        and len({rec[k]["expanded"] for k in PAIR}) == 2,
        "pair reversal",
    )
    test(units["tbm019280"] != pair, "third record")
    scope = index(read("g27/initial/scope"), "node", policy="same_unit")[A1]
    delta = index(read("g27/delta/candidates"), "node")[A1]
    test(
        scope["id"] == delta["id"] == k1
        and (scope["old_scope"], scope["new_scope"], delta["g25_strict"]) == ("missing_b", "direct", "01"),
        "restoration",
    )
    panels = index(read("g27/initial/changes"), "panel", policy="same_unit", node=A1)
    test(
        len(panels) == 6
        and all(
            r["id"] == k1
            and r["old_state"] == "absent"
            and r["new_state"] == "ab"
            and int(r["new_usable"]) == len(items(r["gained_indices"]))
            for r in panels.values()
        ),
        "panel join",
    )
    test(q[A1]["main"] == "not_tested" and q[A1]["contexts"] == "0", "not tested")
    test(
        claim[A1]["status"] == "one"
        and claim[A1]["low"] == claim[A1]["high"] == NINE
        and dst[NINE]["target"] == k1
        and dst[NINE]["source"] == A1,
        "G28 unique",
    )
    test(
        groups[NINE] == {k for k, u in units.items() if u in b[NINE]}
        and PAIR <= groups[NINE]
        and groups[NINE] & anchors == a[k1],
        "full occurrence set",
    )
    restored = {
        "source": A1,
        "target": k1,
        "anchors": sorted(a[k1]),
        "pair": sorted(PAIR),
        "previous_and_revised": pair,
        "expanded": {k: rec[k]["expanded"] for k in PAIR},
        "scope_before_after": [scope["old_scope"], scope["new_scope"]],
        "strict_before_after": delta["g25_strict"],
        "full": NINE,
        "records": sorted(groups[NINE]),
        "usable": {k: int(r["new_usable"]) for k, r in panels.items()},
        "g25_context": q[A1]["main"],
    }
    ctx = index(read(A + "contexts"), "context", node=A2)
    test(
        q[A2]["main"] == "supports"
        and len(ctx) == int(q[A2]["contexts"]) == 3
        and all(r["main"] == "supports" for r in ctx.values()),
        "direct comparisons",
    )
    # Condition 2 retains this older branch because its larger projection
    # is itself displayed in the current strict anchor tree.
    old = groups[BLOCK]
    larger = identity("tbc", old & anchors)
    test(a[k2] < a[larger] == old & anchors and src[larger]["source"] == "i10-n40508", "retained ancestor")
    inside, outside = "tbm019450", "tbm005925"
    test(
        inside in a[k2]
        and outside not in old
        and rec[inside]["expanded"] == rec[outside]["expanded"] == units[inside] == units[outside],
        "unit obstruction",
    )
    test(
        claim[A2]["status"] == "none"
        and claim[A2]["ways"] == "0"
        and not any(r["target"] == k2 for r in dst.values()),
        "no solution",
    )
    blocked = {
        "source": A2,
        "target": k2,
        "anchors": sorted(a[k2]),
        "contexts": {i: r["main"] for i, r in ctx.items()},
        "old_branch": BLOCK,
        "projection": larger,
        "forced_by": inside,
        "forbidden_record": outside,
        "unit": units[inside],
        "ways": claim[A2]["ways"],
        "status": claim[A2]["status"],
    }
    return restored, blocked, b, root28


def histories(rec, anchors, groups, units, full, root):
    views = index(read(C + "trees/views"), "view")
    obs = index(read(C + "results/observations"), "view", field="marine", scope="all")
    hard = index(read(C + "results/exact"), "view", field="marine", scope="all", root="0", cost="1:1")
    nodes = defaultdict(dict)
    for r in read(C + "trees/nodes"):
        v, i = r["view"], r["id"]
        test(i not in nodes[v], "duplicate induced node")
        nodes[v][i] = r
    focus = groups[FOCUS]
    subset = {units[k] for k in focus}
    test(focus == {k for k, u in units.items() if u in subset}, "whole units")
    v = "g28_strict"
    test({r["unit"] for r in nodes[v].values() if r["unit"]} == subset, "induced leaves")
    for i, r in nodes[v].items():
        if r["unit"]:
            test(
                i == r["unit"]
                and r["coding"] == r["records"]
                and items(r["records"]) == {k for k in focus if units[k] == i},
                "G28 records",
            )
    test(
        all(not x & subset or x <= subset or subset < x for x in full.values())
        and [i for i, x in full.items() if subset <= x] == [root],
        "compatible but not displayed",
    )
    old = views["previous_joint"]
    test(
        old["mrca"] == old["material"] == views[v]["material"] == FOCUS
        and views[v]["mrca"] == root
        and views[v]["boundary"] == "compatible"
        and int(views[v]["outside_count"]) == len(full[root] - subset),
        "boundary",
    )
    boundary = {
        "group": FOCUS,
        "records": len(focus),
        "previous_units": len({rec[k]["previous"] for k in focus}),
        "current_units": len(subset),
        "mrca": root,
        "additional_units": len(full[root] - subset),
    }
    x, y = "g27_working", "g27_working_linked"
    tips = focus & anchors
    key = identity("tbc", tips)
    _, tree27, source = tree(read(A + "working"))
    test(tree27[key] == tips and source[key]["source"] == "i10-n00065", "Kew branch")
    test(nodes[x].keys() == nodes[y].keys() and views[x]["mrca"] == views[y]["mrca"] == key, "same scope")
    for i, r in nodes[x].items():
        s = nodes[y][i]
        test(all(r[k] == s[k] for k in r if k not in ("view", "coding")), ("topology", i))
        if r["unit"]:
            test(
                i == r["unit"] == r["coding"] == r["records"]
                and items(s["coding"]) == {j for j in focus if units[j] == units[i]},
                ("coding", i),
            )
    test({r["unit"] for r in nodes[x].values() if r["unit"]} == tips, "anchor leaves")
    test(
        json.loads(obs[x]["source_counts"]) != json.loads(obs[y]["source_counts"])
        and hard[x]["optima"] == hard[y]["optima"]
        and obs[x]["observed"] == obs[y]["observed"] == "96"
        and hard[x]["score"] == hard[y]["score"] == "4",
        "same score",
    )
    scope = {
        "source": "i10-n00065",
        "target": key,
        "topology": views[x]["topology"],
        "optima": hard[x]["optima"],
        "coding": {},
    }
    for v in (x, y):
        n = sum(len(items(r["coding"])) for r in nodes[v].values() if r["unit"])
        test(n == int(views[v]["coding"]) and views[v]["topology"] == scope["topology"], "linked count")
        scope["coding"][v] = n
    v = "onekp"
    ids = {r["unit"] for r in nodes[v].values() if r["unit"]}
    test(
        ids == {k for k in focus if rec[k]["study"] == v}
        and obs[v]["evidence"] == "no_observations"
        and obs[v]["observed"] == "0"
        and int(obs[v]["unknown"]) == len(ids)
        and hard[v]["score"] == "0",
        "empty evidence",
    )
    missing = {"view": v, "records": sorted(ids), "evidence": obs[v]["evidence"], "optima": hard[v]["optima"]}
    return boundary, scope, missing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--legacy", type=Path, help="root of a complete local historical tree")
    mode.add_argument("--emit", action="store_true", help="print current checks and decompressed input hashes")
    args = parser.parse_args()
    summaries = [
        json.loads(raw_file(Path("study") / p / "summary.json"))
        for p in ("g27/delta", "g28/results", "g29/results")
    ]
    versions = [s["version"] for s in summaries]
    test(versions == ["g20261227.27", "g20261227.28", "g20261227.29"], "study revisions")
    test((summaries[1]["condition"], summaries[1]["scope"]) == ("projected", "all18"), "G28 conditioning")
    rec, anchors, groups, units = register()
    restored, blocked, full, root = branches(rec, anchors, groups, units)
    boundary, scope, missing = histories(rec, anchors, groups, units, full, root)
    sources = index(read(REG + "sources"), "path")
    results = {
        "restored": restored,
        "blocked": blocked,
        "boundary": boundary,
        "scope": scope,
        "missing": missing,
    }
    doc = {
        "legacy_locator": {"release": HISTORY, "tel": "0.15.0", "canonical_sha256": CANONICAL},
        "versions": versions,
        "conditions": {"g28": ["all18", "projected", "strict"], "g29": ["marine", "all", "0", "1:1", "hard"]},
        "sha256": files,
        "checks": results,
    }
    if args.emit:
        print(json.dumps(doc, ensure_ascii=False, indent=2, sort_keys=True))
        return
    test(
        doc == json.loads((BASE / "joins.json").read_text(encoding="utf8")),
        "published inputs or results differ",
    )
    print("5 public joins verified. Legacy document is an external locator.")
    if args.legacy:
        import sys

        sys.path.insert(0, str(BASE))
        from legacy import verify

        verify(args.legacy, rec, anchors, groups, results, sources)


if __name__ == "__main__":
    main()
