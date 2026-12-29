"""G72/G75 site data. Verify every group × intervention block against its exact masks."""

from collections import Counter

from tools.export_layers import LAYERS, check

PANELS = ("z24-loci", "onekp-loci", "chen-loci")


def clades():
    from tools.export_research import Tables, by

    t = Tables()
    choices = by(t.read(72, "actions.tsv.gz", "scores"), "panel", "action")
    cases = {}
    for r in t.read(72, "clades.tsv.gz", "scores"):
        c = r["clade"]
        labels = r["kew"].split(",")
        acts = [(choices[p][r[p]]["kew"] or "").split(",") for p in PANELS]
        codes = [
            sum(1 << j for j, v in enumerate(acts) if leaf in v) for leaf in labels
        ]
        check(
            len(labels) == int(r["leaves"])
            and len({*labels}) == len(labels)
            and sum(x != 0 for x in codes) == int(r["matched"])
            and sum(v.bit_count() for v in codes) == int(r["roles"])
            and c not in cases,
            "G72 clade",
        )
        cases[c] = {"tips": labels, "panels": codes}
    cohorts = by(t.read(72, "cohorts.tsv.gz"), "layer", "index")
    sizes = {l: Counter() for l in LAYERS}
    for r in t.read(72, "index.tsv.gz"):
        c, l, j = r["clade"], r["layer"], r["index"]
        if not c:
            check(j == "0", "nonzero control")
            continue
        check(j in cohorts[l] and l not in cases[c], "case index")
        cases[c][l] = int(j)
        sizes[l][j] += 1
    for l in LAYERS:
        check(sum(sizes[l].values()) == len(cases) == 14871, "G72 coverage")
        for j, r in cohorts[l].items():
            check(
                int(r["clades"]) == sizes[l][j]
                and (r["hard_feasible"] == "1") == (r["conflicts"] == "0"),
                "class size and feasibility",
            )
    groups = by(t.read(72, "groups.tsv"), "layer", "node")
    for r in t.read(72, "identity.tsv.gz"):
        if r["original"] is None:
            continue
        it = groups[r["layer"]][r["node"]]
        check(
            all(it[k] == r[k] for k in ("original", "lost", "changed")), "G72 identity"
        )
        it.update(loss=r["loss_mask"], change=r["change_mask"], bounds=[])
    for r in t.read(72, "endpoints.tsv.gz"):
        g = groups[r["layer"]].get(r["node"])
        if g:
            g["bounds"].append(
                {k: v for k, v in r.items() if k not in ("layer", "node")}
            )
    for l, pop in groups.items():
        for item in pop.values():
            union = lost = change = 0
            count = 0
            for row in item["bounds"]:
                m = int(row["mask"], 16)
                check(not m & union and m, "disjoint endpoints")
                union |= m
                if row["unique"] == "0":
                    lost |= m
                elif row["low"] != item["original"]:
                    change |= m
                count += int(row["cases"])
            check(
                union == (1 << len(cohorts[l])) - 1
                and count == len(cases)
                and int(item["loss"], 16) == lost
                and int(item["change"], 16) == change,
                "G72 masks",
            )
    proof = by(t.read(72, "states.tsv.gz", "witness"), "layer", "node", "clade")
    examples = {}
    measured = by(t.read(75, "cases.tsv"), "case")
    for r in t.read(75, "links.tsv"):
        match = measured[r["case"]]
        k = (
            r["layer"],
            r["node"],
            r["clade"],
            r["block"],
            r["cause_block"],
            match["record"],
            match["node"],
            match["question"],
            match["withdrawn"],
        )
        check(k not in examples, "duplicate paired profile")
        examples[k] = r["case"]
    for r in t.read(72, "votes.tsv.gz", "witness"):
        l, n, c = (r[k] for k in ("layer", "node", "clade"))
        example = proof[l][n][c]
        row = {k: v for k, v in r.items() if k not in ("layer", "node", "clade")}
        j = cases[c][l]
        check(
            int(groups[l][n]["loss"], 16) & 1 << j and groups[l][n]["prior"] == "1",
            "wrong G72 proof",
        )
        if r["coverage"] == "measured":
            row["case"] = examples.pop(
                (
                    l,
                    n,
                    c,
                    r["block"],
                    r["cause_block"],
                    r["record"],
                    r["cause"],
                    r["question"],
                    r["withdrawn"],
                )
            )
        example.setdefault("votes", []).append(row)
    check(not examples, "G75 missing backlink")
    summary = by(t.read(72, "summary.tsv"), "layer", "stratum")
    for l, targets in proof.items():
        for n, records in targets.items():
            check(len(records) == int(groups[l][n]["lost"]), "missing case")
            for c, r in records.items():
                check(
                    bool(r["votes"]) and r["kew"].split(",") == cases[c]["tips"],
                    "clade proof identity",
                )
    return {
        "clades": cases,
        "groups": groups,
        "cohorts": cohorts,
        "proof": proof,
        "summary": summary,
        "sources": t.sources,
    }


def matched():
    from tools.export_research import Tables, by

    t = Tables()
    cases = by(t.read(75, "cases.tsv"), "case")
    base = ("panel", "node", "unit", "question", "withdrawn")
    keys = {tuple(v[k] for k in base): i for i, v in cases.items()}
    check(len(cases) == len(keys) == 11, "joint marker keys")
    for name in ("links", "minimum", "grades"):
        for r in t.read(75, name + ".tsv"):
            cases[r.pop("case")].setdefault(name, []).append(r)
    for r in t.read(72, "markers.tsv.gz", "independent/materials"):
        tag = keys[tuple(r[k] for k in base)]
        target = cases[tag].setdefault("markers", [])
        check(len(target) == int(r["position"]), "wrong locus position")
        x = [
            int(r[p + k]) for p in ("", "after_") for k in ("a", "b", "c", "unresolved")
        ]
        check(
            all(a >= b >= 0 for a, b in zip(x[:4], x[4:], strict=True)), "invalid loss"
        )
        target.append([r["locus"], *x])
    for r in cases.values():
        check(
            len(r["markers"]) == 353
            and len(r["minimum"]) == 4
            and len(r["grades"]) == 9
            and len(r["links"])
            and sum(bool(sum(x[1:5])) for x in r["markers"]) == int(r["n"])
            and sum(bool(sum(x[5:])) for x in r["markers"]) == int(r["paired"]),
            "paired data",
        )
    return {"cases": cases, "sources": t.sources}
