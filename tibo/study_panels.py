"""Validate the ordered quartet windows, projected opponents and decisions."""

from collections import defaultdict

from .validate import require

ZONES = ("base", "nearLeft", "nearRight")
WINDOWS = ("M", "S", "N", "E")
SIDES = ("left", "right")


def _direction(n, v):
    return (n == 0) == (v == "missing") and (n == 1) == (v == "single")


def _union_vote(first, second, combined):
    # With one empty part the observations are identical. A direction
    # robust to any single omission in each part also survives their union.
    if first == "missing":
        require(combined == second, "empty part changed direction")
    elif second == "missing" or (first == second and first in ("xz", "xy", "yz")):
        require(combined == first, "inconsistent union of observations")


def panels(items, idx):
    out = {}
    for p in items:
        study = idx[p["study"]]
        allowed = {b["file"] for b in study["bindings"]}
        require(
            study["geometry"] == "exterior" and p["id"].endswith("-" + p["digest"][:20]),
            "bad quartet panel identifier",
        )
        require(
            "registration" in study
            and sum(p[k] for k in "xzyd") <= idx[study["registration"]]["anchorCount"],
            "quartet exceeds registered anchors",
        )
        matrix = idx[p["matrix"]]
        results = idx[p["measurements"]]
        require(
            matrix["id"] in allowed
            and results["id"] in allowed
            and matrix["id"] != results["id"]
            and matrix.get("keys") == ["test"]
            and {"test", "x", "z", "y", "d"} <= set(matrix["columns"])
            and results.get("keys") == ["test", "side", "window"]
            and {"vote", "usable", "half0", "half1", "n0", "n1"} <= set(results["columns"]),
            "quartet source mismatch",
        )
        cells = {(c["side"], c["window"]): c for c in p["windows"]}
        require(
            len(p["windows"]) == len(cells) == 8, "an ordered panel requires both sides of each window"
        )
        for c in cells.values():
            require(
                c["usable"] == c["nEven"] + c["nOdd"]
                and all(
                    _direction(c[n], c[v])
                    for n, v in (("usable", "direction"), ("nEven", "even"), ("nOdd", "odd"))
                ),
                "inconsistent quartet coverage",
            )
        for k in ("usable", "nEven", "nOdd"):
            shared = cells["left", "M"][k]
            for s in SIDES:
                require(
                    cells[s, "M"][k] == shared == cells[s, "S"][k]
                    and shared + cells[s, "E"][k] == cells[s, "N"][k],
                    "nonmatching observation windows",
                )
        for c in cells.values():
            _union_vote(c["even"], c["odd"], c["direction"])
        for s in SIDES:
            for vote in ("direction", "even", "odd"):
                _union_vote(*(cells[s, w][vote] for w in ("S", "E", "N")))
        out[p["id"]] = cells
    return out


def _state(votes):
    if not votes:
        return "not_tested"
    if any(v in ("xy", "yz") for v in votes):
        return "counter"
    return "supports" if all(v == "xz" for v in votes) else "insufficient"


def comparison(r, idx, cells, links):
    """Combine each distinct primary question only once. C is diagnostic."""
    cases = r["comparisons"]
    tags = {e["opponent"] for e in cases}
    branches = [b for e in cases for b in e["branches"]]
    require(
        len(cases) == len(tags) == r["opponents"]
        and len(set(branches)) == len(branches)
        and len({e["candidate"] for e in cases}) <= 1,
        "inconsistent projected opponents",
    )
    primary = set()
    for e in cases:
        base = idx[e["base"]]
        require(
            e["candidate"] != e["opponent"] and base["x"] + base["z"] == r["visible"],
            "different candidate extent",
        )
        for z in (*ZONES, "common"):
            if z not in e:
                continue
            p = idx[e[z]]
            require(
                p["study"] == r["study"]
                and p["d"] <= base["d"]
                and all(p[k] == base[k] for k in "xzy"),
                "changed comparison subjects",
            )
            if z in ZONES:
                primary.add(e[z])
                links[e[z]].add(r["id"])
        a, b = (idx[e[z]]["d"] for z in ZONES[1:])
        common = idx[e["common"]]["d"] if "common" in e else 0
        require(max(0, a + b - base["d"]) <= common <= min(a, b), "impossible common exterior")
        # The near exteriors are subsets of D. Nested sets of equal
        # cardinality have identical members and must reuse the same test.
        for z, size in (("nearLeft", a), ("nearRight", b)):
            require(
                (size != base["d"] or e[z] == e["base"])
                and (size != common or e[z] == e.get("common")),
                "equal exterior split across tests",
            )
        require(
            e["nearLeft"] != e["nearRight"] or common == a,
            "identical exteriors have no proper intersection",
        )
    require(len(primary) == r["tests"], "distinct primary comparison count")
    for window, name in (("M", "matched"), ("N", "native")):
        directions = [cells[t][s, window]["direction"] for t in primary for s in SIDES]
        require(r[name] == _state(directions), "branch verdict disagrees with linked panels")
    if cases:
        halves = all(
            cells[t][s, w][h] == "xz"
            for t in primary
            for s in SIDES
            for w in "MN"
            for h in ("even", "odd")
        )
        require(
            r.get("halves") == halves and (not halves or r["decision"] == "supports"),
            "inconsistent alternating-locus halves",
        )


def align(doc, idx):
    cells = panels(doc["quartetPanels"], idx)
    links = defaultdict(set)
    used = set()
    for r in doc["branchDecisions"]:
        comparison(r, idx, cells, links)
        for case in r["comparisons"]:
            used.update(case[k] for k in (*ZONES, "common") if k in case)
    require(used == cells.keys(), "unreferenced quartet panel")
    for r in doc["quartetTransitions"]:
        test = r["test"]
        require(
            idx[test]["study"] == r["basis"] and links[test] == set(r["claims"]),
            "transition does not trace to its primary questions",
        )
        c = cells[test]
        require(
            all(v["nEven"] <= (r["loci"] + 1) // 2 and v["nOdd"] <= r["loci"] // 2 for v in c.values()),
            "window exceeds original locus order",
        )
        require(
            c["left", "M"]["usable"] == r["usable"]
            and all(
                r[name + s.title()] == c[s, window]["direction"]
                for name, window in (("matched", "M"), ("native", "N"))
                for s in SIDES
            ),
            "transition windows do not match",
        )
