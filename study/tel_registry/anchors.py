"""Join G22 decisions to the exact G10 descendants and later anchor trees."""

from collections import Counter, defaultdict

PEERS = {
    "nuclear": "z24 z24retained z24cut z24raw paired_nuclear paired_kew4",
    "chen": "chen chen50",
    "onekp": "onekp onekpraw",
}
SCREENS = ["local", "published", "no_contrary", "genetic", "both"]


def g22(r, check):
    scores = {s: {r[x] for x in fields.split()} for s, fields in PEERS.items()}
    all_scores = set.union(*scores.values())
    tree = {r["tree_" + s] for s in PEERS}
    check(
        tree <= {"unassessed", "conflict", "shared"}
        and all_scores <= {"ab", "ac", "bc", "absent", "undecided", "unseen", "changed_sister"},
        r["node"],
    )
    local = r["gate"] == "candidate"
    screen = local and "conflict" not in tree
    safe = local and not all_scores & {"ac", "bc"}
    positive = {s for s, x in scores.items() if x == {"ab"}}
    genetic = safe and bool(positive)
    check(positive == set(filter(None, r["confirming"].split(","))), r["node"], "positive")
    flags = [local, screen, safe, genetic, screen and genetic]
    check([int(x) for x in flags] == [int(r[x]) for x in SCREENS], r["node"], "G22 screens")
    return {k for k, f in zip(SCREENS, flags, strict=True) if f}


def audit(root, records, source, helpers):
    check, rows, indexed, tag, models = helpers
    tree = indexed(root, "g23/inputs/scaffold.tsv.gz", "node")
    check(tree == indexed(root, "g27/g23/inputs/scaffold.tsv.gz", "node"), "alignment")
    leaves = {i for i, r in records.items() if r["study"] == "kew4"}
    check(
        len(leaves) == 20475
        and len(tree) == 2 * len(leaves) - 1
        and sum(not r["parent"] for r in tree.values()) == 1,
        "root",
    )
    content = defaultdict(set)
    internal = {}
    for n, r in reversed(tree.items()):
        if r["sample"]:
            check(not content[n] and r["id"] in leaves and records[r["id"]]["sample"] == r["sample"], n)
            content[n].add(r["id"])
        else:
            check(len(content[n]) > 1 and tag("tbc", content[n]) == r["id"], n)
            if r["parent"]:
                internal[n] = r["id"]
        if r["parent"]:
            p = r["parent"]
            check(p in tree and content[p].isdisjoint(content[n]), n, "scaffold")
            content[p].update(content[n])
        else:
            check(content[n] == leaves, n)
    check(len(internal) == len(set(internal.values())) == 20473, "candidates")
    lookup = {k: n for n, k in internal.items()}
    layers = {}
    info = {}
    for key, prefix in [("expanded", ""), ("scoped", "g27/")]:
        marks = {}
        for r in rows(root, prefix + "g23/inputs/candidates.tsv.gz"):
            n = r["node"]
            check(n not in marks and internal[n] == r["id"] and int(r["samples"]) == len(content[n]), n)
            marks[n] = g22(r, check)
        check(marks.keys() == internal.keys(), "missing G22 candidates")
        info[key] = {k: sum(k in m for m in marks.values()) for k in SCREENS}
        layers[key + "_both"] = {n for n, m in marks.items() if "both" in m}
    for study in ("g23", "g24", "g25", "g27/g23", "g27/g24", "g27/g25", "g31", "g33"):
        for layer in ("working", "challenged" if study.endswith("g23") else "strict"):
            col = ("N_" if study == "g31" else "") + layer
            label = study.replace("/", "_") + "_" + col
            found = set()
            for r in rows(root, study + "/results/" + col + ".tsv.gz"):
                if not r["sample"] and r["parent"]:
                    n = r["source"]
                    check(n in internal and n not in found and internal[n] == r["id"], label, n)
                    found.add(n)
            layers[label] = found
    g28 = {}
    unique = {}
    for r in rows(root, "g28/results/claims.tsv.gz"):
        n, s = r["node"], r["layer"]
        check(internal[n] == r["target"] and n in layers["g27_g25_" + s] and (n, s) not in g28, n, s)
        g28[n, s] = r["status"]
        if r["status"] == "one":
            check(r["low"] == r["high"] and r["ways"] == "1", n, s, "G28 one")
            unique[n, s] = r["low"]
    check(len(g28) == sum(len(layers["g27_g25_" + x]) for x in ("working", "strict")), "G28 coverage")
    expected = {p + "_" + m for p in ("previous", "expanded") for m in models}
    result = [["group", "anchors", "projection", "node", "tested", *layers, "g28_working", "g28_strict"]]
    counts = Counter()
    for k, r in sorted(source.items()):
        views = set(r["history"].split(","))
        stable = expected <= views
        check(stable == ("expanded_stable" in views), k, "stability")
        if not stable:
            check("expanded_tested" not in views, k)
            continue
        subset = r["set"] & leaves
        projection = tag("tbc", subset) if len(subset) > 1 else ""
        n = lookup.get(projection, "")
        check((not n and len(subset) == 1) or (n and subset == content[n]), k, "stable projection")
        for s in ("working", "strict"):
            if (n, s) in g28:
                check(
                    g28[n, s] in ("one", "many") and unique.get((n, s), k) == k, k, s, "common expression"
                )
        tested = n in layers["expanded_both"]
        check(tested == ("expanded_tested" in views), k, "tested")
        counts[n] += int(tested)
        result.append(
            [
                k,
                len(subset),
                projection,
                n,
                int(tested),
                *[int(n in ids) if n else "" for ids in layers.values()],
                g28.get((n, "working"), ""),
                g28.get((n, "strict"), ""),
            ]
        )
    info["stable"] = len(result) - 1
    info["tested"] = sum(counts.values())
    info["tested_nodes"] = sum(bool(v) for v in counts.values())
    info["multiple"] = {n: v for n, v in sorted(counts.items()) if v > 1}
    info["tested_in_layers"] = {label: sum(counts[n] for n in ids) for label, ids in layers.items()}
    info["tested_nodes_in_layers"] = {
        label: sum(counts[n] > 0 for n in ids) for label, ids in layers.items()
    }
    info["tested_claims"] = {
        s: dict(Counter(g28.get((n, s), "absent") for n, m in counts.items() for _ in range(m)))
        for s in ("working", "strict")
    }
    info["g22_new_nodes"] = sorted(layers["scoped_both"] - layers["expanded_both"])
    info["g22_lost_nodes"] = sorted(layers["expanded_both"] - layers["scoped_both"])
    return result, info
