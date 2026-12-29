"""Project the frozen G76/G79/G82/G85 tables, keeping exact fractions and empty cells."""

from collections import Counter

from tools.export_layers import check


def export():
    from tools.export_research import Tables

    tables = Tables()
    data = {"sources": tables.sources}
    key = ("version", "panel", "node", "block", "record")
    for name, study, file, extra in (
        ("distance", 76, "summary.tsv", ()),
        ("layers", 76, "profiles.tsv.gz", ("step",)),
        ("weight", 79, "summary.tsv", ()),
        ("equal", 79, "profiles.tsv.gz", ("step",)),
        ("positions", 79, "positions.tsv", ("window",)),
        ("changes", 79, "differences.tsv", ("window", "source")),
    ):
        items = data[name] = list(tables.read(study, file))
        check(
            len(items) == len({tuple(r[c] for c in key + extra) for r in items}),
            name + " key",
        )
        counts = Counter(tuple(r[c] for c in key) for r in items)
        check(
            len(counts) == 56
            and all(
                counts[tuple(r[c] for c in key)]
                == (
                    int(r["steps"])
                    if name in ("layers", "equal")
                    else {"changes": 4, "positions": 5}.get(name, 1)
                )
                for r in data["distance"]
            ),
            name + " coverage",
        )
    for a, b in zip(data["layers"], data["equal"], strict=True):
        check(
            all(a[k] == b[k] for k in (*key, "step", "cumulative"))
            and a["near_n"] == b["n"]
            and a["near_K"] == b["leaf_K"]
            and a["near_Z"] == b["leaf_Z"],
            "G76/G79 mismatch",
        )
    for name, file, folder, size in (
        ("five", "profiles.tsv", "results", 288),
        ("switches", "changes.tsv", "results", 384),
        ("triples", "frequencies.tsv", "results", None),
        ("withdrawals", "withdrawals.tsv", "independent", 1728),
        ("topologies", "trees.tsv", "counts", 26),
        ("coverage", "coverage.tsv", "counts", 54),
    ):
        items = data[name] = list(
            tables.read(70 if name == "coverage" else 82, file, folder)
        )
        check(size is None or len(items) == size, name + " coverage")
    profile = key + ("source", "window")
    totals = Counter()
    for r in data["triples"]:
        totals[tuple(r[k] for k in profile)] += int(r["count"])
    for r in data["five"]:
        check(
            totals.pop(tuple(r[k] for k in profile)) == int(r["quintets"]), "G82 totals"
        )
    check(not totals, "orphan triples")
    for name, file, size in (
        ("native", "profiles.tsv", 156),
        ("rules", "decisions.tsv", 234),
        ("graph", "summary.tsv", 162),
        ("edges", "edges.tsv.gz", 2818),
    ):
        items = data[name] = list(tables.read(85, file))
        check(len(items) == size, "G85 " + name)
    condition = ("panel", "window", "test", "defer")
    left = Counter(tuple(r[c] for c in condition) for r in data["edges"])
    for r in data["graph"]:
        check(
            left.pop(tuple(r[c] for c in condition), 0) == int(r["remaining"]),
            "G85 graph mismatch",
        )
    check(not left, "G85 orphan scenario")
    return data
