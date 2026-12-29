"""Small, exact projections for the pooled-demand and orchid case pages."""

from collections import Counter
from math import prod

from tools.export_layers import check


def export():
    from tools.export_research import Tables

    tables = Tables()
    result = {"sources": tables.sources}
    for key, study, file, size in (
        ("summary", 88, "summary.tsv", 3),
        ("options", 88, "options.tsv.gz", 98),
        ("witnesses", 88, "sources.tsv.gz", 51),
        ("joint", 91, "summary.tsv", 1),
        ("nodes", 91, "nodes.tsv", 432),
        ("patterns", 91, "patterns.tsv", 112),
        ("pairs", 91, "pairs.tsv.gz", 351),
        ("expanded", 94, "summary.tsv", 1),
        ("blocks", 94, "blocks.tsv", 5),
        ("histogram", 94, "histogram.tsv", 192),
        ("boundary", 94, "boundary.tsv.gz", 118),
        ("full", 97, "summary.tsv", 3),
        ("dominance", 97, "dominance.tsv", 4),
        ("pooled", 100, "summary.tsv", 3),
        ("plans", 100, "plans.tsv", 96),
        ("effects", 100, "effects.tsv", 42),
        ("neighbors", 100, "comparisons.tsv.gz", 304),
        ("positions", 103, "positions.tsv.gz", 584),
        ("factors", 103, "factors.tsv", 13),
        ("units", 103, "units.tsv", 12),
        ("guards", 103, "guards.tsv", 2),
        ("other", 103, "other.tsv", 3),
        ("profiles", 106, "profiles.tsv.gz", 112),
        ("changes", 106, "changes.tsv", 48),
        ("conditions", 106, "conditions.tsv", 6),
        ("materials", 106, "materials.tsv", 4),
        ("arms", 106, "arms.tsv", 6),
    ):
        folder = {"arms": "counts", "materials": "evidence"}.get(key, "results")
        values = tables.read(study, file, folder)
        if key == "boundary":
            values = (r for r in values if r["block"] != r["other_block"])
        if key == "witnesses":
            values = (r for r in values if r["conflict"] == "1")
        if key == "neighbors":
            values = (
                {k: v for k, v in r.items() if not k.startswith(("count_", "cost_"))}
                for r in values
            )
        entries = result[key] = list(values)
        check(len(entries) == size, "G" + str(study) + " " + file)
    weights = Counter(
        (r["block"], r["option"]) for r in tables.read(94, "patterns.tsv.gz")
    )
    for r in result["patterns"]:
        r["positions"] = str(weights.pop((r["block"], r["option"])))
    check(list(weights.values()) == [137], "G94 fifth block")
    plans = {r["plan"]: r for r in result["plans"]}
    check(len(plans) == 96, "plans")
    for r in plans.values():
        selected = [
            int(x["factor"])
            for x in result["factors"]
            if x["choice"]
            == "".join(r["choices"][int(j)] for j in x["indices"].split(","))
        ]
        check(len(selected) == 6 and prod(selected) == int(r["assignments"]), "factors")
    for r in result["neighbors"]:
        for sign in ("in", "out"):
            s = plans[r["plan_" + sign]]["choices"]
            j = int(r["index"])
            check(
                s[j] == sign[0].upper() and s[:j] + s[j + 1 :] == r["other"], "neighbor"
            )
    return result
