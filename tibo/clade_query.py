"""Query G72 member sets and G75 matched-marker diagnostics from the public tables."""

import argparse
import json
from collections import defaultdict

from .boundary_input import LAYERS, SOURCES
from .clade_matched import DATA
from .clade_matched import RESULTS as PAIRED
from .clade_paths import HOME, RESULTS, SCORES
from .early_decisions import source
from .systematics import ensure, rows


def one(records, message):
    first = next(records, None)
    ensure(first is not None and next(records, None) is None, message)
    return first


def query(layer, node, clade):
    selected = one(
        (r for r in rows(source(SCORES, "clades.tsv.gz")) if r["clade"] == clade),
        "Use a G10 clade containing 2 through 8 original tips",
    )
    actions = {
        r["panel"]: r
        for r in rows(source(SCORES, "actions.tsv.gz"))
        if selected[r["panel"]] == r["action"]
    }
    ensure(set(actions) == SOURCES.keys(), "incomplete clade registration")
    item = one(
        (
            r
            for r in rows(source(RESULTS, "groups.tsv"))
            if r["layer"] == layer and r["node"] == node
        ),
        "Select a G40 newly unique target in this layer",
    )
    index = one(
        (
            r
            for r in rows(source(RESULTS, "index.tsv.gz"))
            if r["layer"] == layer and r["clade"] == clade
        ),
        "unindexed withdrawal",
    )["index"]
    cohort = one(
        (
            r
            for r in rows(source(RESULTS, "cohorts.tsv.gz"))
            if r["layer"] == layer and r["index"] == index
        ),
        "unknown cohort",
    )
    bit = 1 << int(index)
    row = one(
        (
            r
            for r in rows(source(RESULTS, "endpoints.tsv.gz"))
            if r["layer"] == layer and r["node"] == node and int(r["mask"], 16) & bit
        ),
        "ambiguous member bounds",
    )
    result = {k: row[k] for k in ("low", "high", "min_units", "max_units", "ways")}
    result["outcome"] = (
        "lost"
        if row["unique"] == "0"
        else "same"
        if row["low"] == item["original"]
        else "changed"
    )

    def matches(r):
        return (r["layer"], r["node"], r["clade"]) == (layer, node, clade)

    votes = [r for r in rows(source(HOME / "witness", "votes.tsv.gz")) if matches(r)]
    cases = sorted({r["case"] for r in rows(source(PAIRED, "links.tsv")) if matches(r)})
    hard = cohort["hard_feasible"] == "1"
    return {
        "layer": layer,
        "target": node,
        "clade": selected,
        "references": {
            p: list(filter(None, actions[p]["kew"].split(","))) for p in SOURCES
        },
        "conflicts": int(cohort["conflicts"]),
        "deferred": int(cohort["deferred"]),
        "original": item["original"],
        "prior": item["prior"] == "1",
        "hard_membership": result if hard else None,
        "deferred_membership": None if hard else result,
        "witnesses": votes,
        "matched_cases": cases,
    }


def matched(case, locus=None):
    item = one(
        (r for r in rows(source(PAIRED, "cases.tsv")) if r["case"] == case),
        "unknown comparison",
    )
    selections = defaultdict(list)
    for name in ("links", "grades", "minimum", "switches"):
        for row in rows(source(PAIRED, name + ".tsv")):
            if row["case"] == case:
                selections[name].append(row)
    if locus is not None:
        selections["marker"] = one(
            (
                r
                for r in rows(source(DATA, "markers.tsv.gz"))
                if r["locus"] == locus
                and all(
                    item[k] == r[k]
                    for k in ("panel", "node", "unit", "question", "withdrawn")
                )
            ),
            "unknown locus",
        )
    return {"comparison": item, **selections}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(required=True)
    group = cmd.add_parser("group")
    group.add_argument("layer", choices=LAYERS)
    group.add_argument("node")
    group.add_argument("clade")
    group.set_defaults(fn=query)
    score = cmd.add_parser("matched")
    score.add_argument("case")
    score.add_argument("--locus")
    score.set_defaults(fn=matched)
    args = vars(parser.parse_args())
    command = args.pop("fn")
    try:
        print(json.dumps(command(**args), indent=2))
    except ValueError as exc:
        parser.error(str(exc))
