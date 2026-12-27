"""Run after grade.py. Independently contrast the G33 public tables and anchor trees."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

G33 = Path("study/g33")
G31 = Path("study/g31/results")
RANGES = ("M", "S", "N", "E", "MN")


def require(ok, *context):
    if not ok:
        raise ValueError(context)


def index(path, *fields):
    seen = {}
    with (
        gzip.open(path, "rt", encoding="utf8") if path.suffix == ".gz" else path.open(encoding="utf8")
    ) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = tuple(r[k] for k in fields)
            if len(key) == 1:
                key = key[0]
            require(key not in seen, path, key)
            seen[key] = r
    return seen


def outcome(pairs, empty=False):
    # One pair is two versions for one test and one window.
    directions = {"xz", "xy", "yz"}
    disagreement = any(a["vote"] != b["vote"] and {a["vote"], b["vote"]} <= directions for a, b in pairs)
    results = {c["vote"] for pair in pairs for c in pair}
    halves = {c[h] for pair in pairs for c in pair for h in ("half0", "half1")}
    if results & {"xy", "yz"}:
        call = "counter"
    elif not empty and results == {"xz"}:
        call = "supports"
    else:
        call = "insufficient"
    return call, str(int(not empty and halves == {"xz"})), str(int(disagreement))


def each_case(panels):
    source = index(G33 / "inputs/cases.tsv.gz", "node", "b_sha256")
    main = index(G33 / "results/cases.tsv.gz", "node", "b_sha256")
    require(source.keys() == main.keys(), "case keys")
    by_node = defaultdict(list)
    for key, r in source.items():
        by_node[key[0]].append(r)
        for w in RANGES:
            status = combined(panels, [r], w)
            require(
                status == tuple(main[key][w + k] for k in ("", "_halves", "_divergent")), key, w, status
            )
    return by_node


def combined(panels, batch, w):
    if not batch:
        return "not_tested", "", ""
    ids = {r[k] for r in batch for k in ("base", "a", "b")}
    pairs = [(panels[q, t, "left"], panels[q, t, "right"]) for q in ids if q for t in w]
    return outcome(pairs, "" in ids)


def contrasts(panels, by_node):
    q = index(G33 / "results/contrasts.tsv.gz", "test")
    active = defaultdict(set)
    for batch in by_node.values():
        for r in batch:
            for k in ("base", "a", "b", "common"):
                if r[k]:
                    active[r[k]].add(k)
    require(q.keys() == active.keys(), "contrast keys")

    def opposed(a, b):
        return str(int(a != b and {a, b} <= {"xz", "xy", "yz"}))

    for key, record in q.items():
        zones = active[key]
        require(
            set(record["zones"].split(",")) == zones and int(record["primary"]) == int(zones != {"common"}),
            key,
            "zones",
        )
        for w in "MSNE":
            a, b = (panels[key, w, s]["vote"] for s in ("left", "right"))
            require(
                (a, b, opposed(a, b)) == tuple(record[w + "_" + s] for s in ("left", "right", "opposed")),
                key,
                w,
            )
        for s in ("left", "right"):
            require(opposed(*(panels[key, w, s]["vote"] for w in "MN")) == record[s + "_flip"], key, s)


def blockers(panels, by_node):
    seen = index(G33 / "results/blockers.tsv.gz", "node", "test", "side", "window")
    strict = {
        r["source"]
        for r in index(G31 / "N_strict.tsv.gz", "id").values()
        if r["parent"] and not r["sample"]
    }
    expected = {}
    for n, batch in by_node.items():
        for test in {r[k] for r in batch for k in ("base", "a", "b") if r[k]}:
            for w in "MN":
                for side in ("left", "right"):
                    vote = panels[test, w, side]["vote"]
                    neg = vote in ("xy", "yz")
                    reject = n in strict and vote != "xz"
                    if neg or reject:
                        expected[n, test, side, w] = (vote, str(int(neg)), str(int(reject)))
    require(
        expected == {k: (r["vote"], r["working"], r["strict"]) for k, r in seen.items()}, "blocker rows"
    )


def check_filters(folder, panels, by_node):
    main = index(G33 / "results/decisions.tsv.gz", "node")
    ours = index(folder / "decisions.tsv.gz", "node")
    require(main.keys() == ours.keys(), "node keys")
    keep = {"working": set(), "strict": set()}
    for node, v in ours.items():
        batch = by_node.get(node, [])
        r = main[node]
        require(
            r["id"] == v["id"] and int(v["cases"]) == len(batch) == int(r["opponents"]), node, "opponents"
        )
        for w in RANGES:
            status, halves, _ = combined(panels, batch, w)
            require((status, halves) == (r[w], r[w + "_halves"]), node, w, status, halves)
            if w in ("S", "E"):
                continue
            reason = v[w + "_reason"]
            if reason in ("missing", "single", "mixed", "empty_D"):
                reason = "insufficient"
            require(reason == status, node, w, "status")
            for layer, retained in keep.items():
                k = w + "_" + layer
                require(v[k] == r[k], node, k)
                if w == "MN" and int(v[k]):
                    retained.add(v["id"])
    return keep


def disputes(keep, by_node, report):
    previous = index(G31 / "disputed.tsv", "node")
    targets = {k: r["id"] for k, r in previous.items() if r["N_working"] == "1"}
    targets.update({n: batch[0]["id"] for n, batch in by_node.items()})
    for name in ("disputed", "retained"):
        actual = index(G33 / ("results/" + name + ".tsv"), "node")
        require(
            {k: r["id"] for k, r in actual.items()}
            == {k: v for k, v in targets.items() if name == "disputed" or v in keep["strict"]},
            name,
        )
    public = json.loads((G33 / "results/summary.json").read_text())["per_filter"]
    for w, item in report["layers"].items():
        strict = public[w + "_strict"]
        require(item["working"] == public[w + "_working"]["count"], w, "working counts")
        for own, other in [
            ("strict", "count"),
            ("old_disputed_kept", "earlier"),
            ("both_disputed", "both"),
            ("strict_crossed", "kew3"),
            ("strict_disputed_union", "all_disputes"),
        ]:
            require(item[own] == strict[other], w, own)
        require(
            item["strict_crossed_unique"] == strict["new_projection"]["one"]
            and item["strict_disputed_unique"] == strict["joint_projection"]["one"],
            w,
            "G28",
        )


def tree(layer, keep):
    old = index(G31 / ("N_" + layer + ".tsv.gz"), "id")
    new = index(G33 / ("results/" + layer + ".tsv.gz"), "id")
    expected = keep | {k for k, r in old.items() if not r["parent"] or r["sample"]}
    require(expected == new.keys() and expected <= old.keys(), layer, "vertex set")
    for k, r in new.items():
        base = old[k].copy()
        visited = {k}
        while base["parent"] and base["parent"] not in expected:
            parent = base["parent"]
            require(parent not in visited, layer, k, "cycle")
            visited.add(parent)
            base["parent"] = old[parent]["parent"]
        require(base == r, k, "contraction", base, r)
    return len(new)


def run(folder):
    report = json.loads((folder / "summary.json").read_text())
    manifest = json.loads((G33 / "counts/index.json").read_text())
    require(
        {r["file"]: {k: r[k] for k in ("sha256", "bytes")} for r in manifest["trials"]}
        == report["digests"],
        "tape SHA-256",
    )
    require(report["unique_partitions"] == manifest["partition_tests"], "unique partition count")
    for name in ("coverage.tsv.gz", "panels.tsv.gz"):
        require(
            gzip.decompress((folder / name).read_bytes())
            == gzip.decompress((G33 / "counts" / name).read_bytes()),
            name,
        )
    panels = index(folder / "panels.tsv.gz", "test", "window", "side")
    by_node = each_case(panels)
    contrasts(panels, by_node)
    blockers(panels, by_node)
    keep = check_filters(folder, panels, by_node)
    disputes(keep, by_node, report)
    output = {
        "panels": len(panels),
        "cases": sum(map(len, by_node.values())),
        "crossed": len(by_node),
        "total_vertices": {layer: tree(layer, ids) for layer, ids in keep.items()},
    }
    print(json.dumps(output, sort_keys=True))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--graded", type=Path, required=True)
    run(cli.parse_args().graded)
