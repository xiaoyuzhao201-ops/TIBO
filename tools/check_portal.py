"""Audit public web tables and independently recover their direct test regions.

Run from the repository root. No source materials outside Git or network needed.
The primary votes are checked against the summaries, not recounted from gene trees.
"""

import csv
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

DATA = Path("site/data")
STUDY = Path("study/g23")


def require(test, message):
    if not test:
        raise ValueError(message)


def table(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def read(name):
    with gzip.open(DATA / f"{name}.json.gz", "rt", encoding="utf-8") as f:
        return json.load(f)


def checksums():
    manifest = (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines()
    got = []
    for p in sorted(DATA.iterdir()):
        if p.name.endswith((".tsv", ".json.gz")):
            raw = gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
            got.append(f"{hashlib.sha256(raw).hexdigest()}  {p.name.removesuffix('.gz')}")
    require(got and got == manifest, "uncompressed data checksums differ")


def descendants(rows, labels):
    """Reconstruct descendant leaves, requiring exactly one root and a connected tree."""
    desc = [set() for _ in rows]
    keys = set()
    tips = set()
    for i in reversed(range(len(rows))):
        parent, key = rows[i][:2]
        require(key and key not in keys, f"duplicate ID {key}")
        keys.add(key)
        require(0 <= parent < i if i else parent == -1, f"parent of {key}")
        label = labels(rows[i])
        if label:
            require(label not in tips and not desc[i], f"duplicate or invalid leaf {label}")
            desc[i].add(label)
            tips.add(label)
        require(desc[i], f"empty subtree {key}")
        if parent >= 0:
            desc[parent].update(desc[i])
    require(tips == desc[0], "unconnected leaves")
    return desc


def matching(ordinal, samples):
    pairs = defaultdict(dict)
    for r in table(STUDY / "inputs/matching.tsv.gz"):
        peer, policy = r["peer"], r["policy"]
        if policy not in ("same_unit", "literal_runs"):
            continue
        left, right = int(r["left"]), r["peer_sample"]
        m = pairs[peer, policy]
        require(
            ordinal[left][2] == samples[right][2] and samples[right][3] == peer,
            f"unit or source mismatch for {right}",
        )
        require(left not in m, f"duplicate pairing for {left}")
        m[left] = right
    for m in pairs.values():
        require(len(set(m.values())) == len(m), "paired specimens must be one to one")
    require(sum(map(len, pairs.values())) == 15834, "pair count")
    return pairs


def panel(key, row, expected):
    require(0 <= row["usable"] <= row["loci"] and row["n0"] + row["n1"] == row["usable"], key)
    for name, val in row.items():
        if name in ("vote", "half0", "half1"):
            ok = expected[name] == val
        elif name in ("usable", "loci", "n0", "n1"):
            ok = int(expected[name]) == val
        else:
            ok = float(expected[name]) == val if expected[name] else val is None
            threshold = 2 if name.startswith("min_") else 1
            ok = ok and (
                val is None if row["usable"] < threshold else val is not None and 0 <= val <= 1
            )
        require(ok, f"{key} {name}")
    if row["usable"]:
        require(
            math.isclose(sum(row[k] for k in ("xz", "xy", "yz", "unresolved")), 1, abs_tol=1e-10), key
        )


def run():
    checksums()
    catalog = read("catalog")["rows"]
    samples = {r[1]: r for r in catalog}
    ids = {r[0]: r for r in catalog}
    require(len(samples) == len(ids) == len(catalog) == 30770, "source IDs")
    names = read("names")
    require({r[8] for r in catalog if r[8]} == set(names), "WCVP coverage")
    require(all(l and l[0][0] == k for k, l in names.items()), "accepted names")
    units = {r[2] for r in catalog}
    require(
        descendants(read("joint"), lambda r: r[1] if len(r) == 2 else None)[0] == units,
        "joint tree vs registry",
    )
    anchor = read("g23")
    rows = anchor["nodes"]
    ordinal = {r[2]: ids[r[1]] for r in rows if r[2]}
    require(set(ordinal) == set(range(1, 20476)), "anchor ordinals")
    require(all(record[1] == f"k4-s{i:05d}" for i, record in ordinal.items()), "Kew tip order")
    ad = descendants(rows, lambda r: r[2])
    for i, r in enumerate(table(STUDY / "inputs/scaffold.tsv.gz")):
        parent, key, pos = rows[i][:3]
        require(
            key == r["id"]
            and (r["parent"] == f"i10-n{parent + 1:05d}" if parent >= 0 else not r["parent"])
            and r["sample"] == (ordinal[pos][1] if pos else ""),
            f"G10 scaffold {key}",
        )
    require(i + 1 == len(rows), "incomplete scaffold")
    for j, view in enumerate(anchor["views"][:3]):
        keep = {r[1] for r in rows if len(r) > 3 and r[3] & (1 << j)}
        want = {r["id"] for r in table(STUDY / "results/decisions.tsv.gz") if r[view] == "1"}
        require(keep == want and len(keep) == anchor["counts"][view], f"mask {view}")
    fit = read("g11")
    g11d = descendants(fit["nodes"], lambda r: r[1] if r[1] in ids else None)
    require(g11d[0] == {v[0] for v in ordinal.values()}, "G11 vs anchor")
    trees = {}
    for peer in ("nuclear", "chen", "onekp", "kew4", "dates"):
        data = read(peer)["rows"]
        desc = descendants(data, lambda r: r[2])
        domain = {s for s, r in samples.items() if r[3] == ("nuclear" if peer == "dates" else peer)}
        require(
            desc[0] == domain if peer != "dates" else desc[0] < domain and len(desc[0]) == 9511, peer
        )
        trees[peer] = {r[1]: group for r, group in zip(data, desc)}
    pairs = matching(ordinal, samples)
    cases = {r["node"]: r for r in anchor["cases"]}
    tests = read("evidence")
    require(len(cases) == 322 and set(cases) == set(tests) == set(fit["cases"]), "case links")
    expected = {
        (r["test"], r["side"]): r
        for r in table(STUDY / "results/evidence.tsv.gz")
        if r["profile"] == "main"
    }
    findings = {
        r["test"]: r for r in table(STUDY / "results/comparisons.tsv.gz") if r["primary"] == "1"
    }
    hits, touched = Counter(), 0
    shared = {frozenset(g) for g in trees["kew4"].values()}
    strict, split, absent = 0, 0, set()
    for k, trials in tests.items():
        i = int(k[5:]) - 1
        group = ad[i]
        c = cases[k]
        require(rows[i][1] == c["id"] == fit["cases"][k]["id"], k)
        require(len(trials) == int(c["comparisons"]), k)
        if c["prior_genetic"] == "1" and c["main"] == "supports":
            strict += 1
            if frozenset(ordinal[v][1] for v in group) not in shared:
                absent.add(k)
            if c["halves"] == "supports" and fit["cases"][k]["locus_review"] == "1":
                require(k not in absent, f"not shared with Kew: {k}")
                split += 1
        for row in trials:
            peer, policy, key = row["peer"], row["policy"], row["test"]
            source = findings.pop(key)
            require(
                source["node"] == k
                and all(
                    row[name] == source[name]
                    for name in ("peer", "policy", "branch", "projected", "verdict", "first", "second")
                ),
                key,
            )
            m = pairs[peer, policy]
            target = trees[peer][row["branch"]]
            a = group & m.keys()
            b = {l for l, r in m.items() if r in target}
            for field, region in (("x", a & b), ("z", a - b), ("y", b - a)):
                require(region == set(row[field]) and len(region) == len(row[field]) > 0, (key, field))
            require(row["d"] == len(m) - len(a | b), (key, "d"))
            for projected in row["projected"].split(","):
                require({l for l, r in m.items() if r in trees[peer][projected]} == b, (key, projected))
                touched += 1
            for side in ("left", "right"):
                panel((key, side), row[side], expected[key, side])
            hits[row["verdict"]] += 1
    require(not findings and sum(hits.values()) == 2220 and touched == 2287, "coverage")
    require((strict, split, absent) == (31, 16, {"i10-n14108", "i10-n17127"}), "Kew comparison")
    print(
        "Validated 30,770 records, 22,006 units, three G23 masks, 322 cases,",
        f"{sum(hits.values()):,} tests and {touched:,} projected edges.",
        dict(hits),
    )
    print("Full Kew membership matches: 29/31, including all 16 split + G11 cases.")


if __name__ == "__main__":
    run()
