"""Post hoc elementary lower and upper certificates, independent of the min-cut code."""

import argparse
from collections import defaultdict
from pathlib import Path

from .history import HERE, LAYERS, check, items, read, sign
from .storage import Tables, destination


def run(study, output):
    destination(output)
    tables = Tables(HERE / "direct", output)
    units = {}
    anchor = {}
    record_unit = {}
    for row in read(study / "g28/results/units.tsv.gz"):
        k = row["unit"]
        rr = set(items(row["records"]))
        check(
            k == sign("tbu", rr)
            and k not in units
            and all(r not in record_unit for r in rr),
            ("unit", k),
        )
        units[k] = rr
        if row["anchor"]:
            check(row["anchor"] in rr, ("wrong anchor", k))
            anchor[k] = row["anchor"]
        for r in rr:
            record_unit[r] = k
    focal = set(anchor.values())
    check(
        (len(units), len(focal), len(record_unit)) == (22005, 20475, 30770),
        "registration coverage",
    )
    registry = {r["record"]: r for r in read(study / "registry/inputs/records.tsv.gz")}
    check(
        focal == {k for k, r in registry.items() if r["study"] == "kew4"}
        and registry.keys() == record_unit.keys(),
        "raw population",
    )
    edges = {}
    pure = {}
    for row in read(study / "registry/inputs/clades.tsv.gz"):
        rr = frozenset(f"tbm{int(i):06d}" for i in items(row["records"]))
        check(sign("tbg", rr) == row["id"], "historical ID")
        hits = rr & focal
        if hits:
            edges[row["id"]] = rr, hits
        else:
            pure[row["id"]] = rr
    check(len(pure) == 295, "historical edge coverage")
    results = []
    reference = list(read(study / "g40/constraints/cuts/minimum.tsv"))
    summary = []
    for layer in LAYERS:
        # Construct anchor sets by merging children, not via tree intervals.
        vertices = list(read(study / f"g27/g25/results/{layer}.tsv.gz"))
        groups = defaultdict(set)
        for row in reversed(vertices):
            k = row["id"]
            if row["sample"]:
                groups[k] = {row["sample"]}
            else:
                check(sign("tbc", groups[k]) == k, "internal anchor signature")
            if row["parent"]:
                groups[row["parent"]].update(groups[k])
        check(groups[vertices[0]["id"]] == focal, "tree coverage")
        retained = [
            rr
            for rr, hits in edges.values()
            if len(hits) == 1 or sign("tbc", hits) in groups
        ]
        node = {r["source"]: groups[r["id"]] for r in vertices if not r["sample"]}
        done = set()
        forced_edges = set()
        for row in reference:
            if row["layer"] != layer or row["status"] != "recovered":
                continue
            target = row["node"]
            group = node[target]
            check(target not in done, "duplicate target")
            done.add(target)
            chosen = {record_unit[r] for r in group} | set(items(row["extras"]))
            raw = set().union(*(units[x] for x in chosen))
            check(
                raw & focal == group
                and sign("tbg", raw) == row["witness"]
                and len(chosen) == int(row["units"])
                and len(raw) == int(row["records"]),
                ("complete witness", target),
            )
            # All preserved conditions on the original records must be met.
            check(
                all(raw.isdisjoint(e) or e <= raw or raw <= e for e in retained),
                ("projected overlap", target),
            )
            broken = {k for k, e in pure.items() if e & raw and e - raw}
            check(
                broken == set(items(row["removed"])) == set(items(row["required"]))
                and len(broken) == int(row["cost"]),
                ("broken edge set", target),
            )
            for k in sorted(broken):
                sides = [[], []]
                for r in sorted(pure[k]):
                    a = anchor.get(record_unit[r])
                    if not a:
                        continue
                    same = ",".join(
                        p
                        for p in ("previous", "expanded")
                        if registry[r][p] == registry[a][p]
                    )
                    if same:
                        sides[int(a not in group)].append((r, a, record_unit[r], same))
                check(all(sides), ("need a longer raw proof", target, k))
                results.append((layer, target, k, *sides[0][0], *sides[1][0]))
            forced_edges.update(broken)
        summary.append(
            (
                layer,
                len(done),
                len(retained),
                len(forced_edges),
                sum(r[0] == layer for r in results),
            )
        )
    tables.table(
        "pairs.tsv",
        "layer node edge record_in anchor_in unit_in registration_in record_out anchor_out unit_out registration_out",
        sorted(results),
    )
    tables.table(
        "summary.tsv",
        "layer recovered nonempty_edges distinct_empty_edges pairs",
        summary,
    )
    tables.table("manifest.tsv", "file rows sha256", tables.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    run(args.study, args.out)
