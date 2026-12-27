"""G37. Inspect a historical counterexample by original candidate, question or locus."""

import argparse
import json
from math import prod
from pathlib import Path

from . import early_decisions, early_members, early_profiles, early_windows
from .early_counts import (
    COLUMNS,
    GENES,
    SIGNALS,
    Questions,
    source_tables,
    versions,
)
from .early_decisions import G33, PROFILES, RESULTS, VERSION, source
from .early_profiles import (
    CELL,
    LAYERS,
    QUESTIONS,
    load_scope,
    manifest,
    read_panel,
)
from .kew_prior import expand
from .quartet_rows import direction, distances, encode, integers, leaves
from .systematics import ensure, rows


def table(folder, name):
    return rows(source(folder, name + ".tsv.gz"))


def components(panel):
    ensure(panel in LAYERS, "unknown panel")
    if panel.startswith("n"):
        v = versions(panel[1] + "34")[0]
        return v, (v,)
    pool = versions(panel[1:4])
    return next(v for v in pool if v[0] == panel[-1]), pool


def example(panel, test, gene, choice=None, show_material=False):
    """One quartet is only an example. Return the complete integers beside it."""
    inventory, _ = load_scope()
    files = manifest(inventory)
    ensure(gene in GENES and test in inventory, "wrong locus or query")
    offset = CELL.size * (GENES.index(gene) * len(inventory) + list(inventory).index(test))
    selected, shared = components(panel)
    values = CELL.unpack_from(read_panel(panel, files), offset)
    pack = next(r for k, r in source_tables() if k == gene)
    q = Questions()
    source_arms = next(r for r in rows(QUESTIONS / "matrix.tsv.gz") if r["test"] == test)
    arms = expand(source_arms, set(q.pairs))
    keep = set(q.pairs)
    for v in shared:
        keep.intersection_update(q.tips[i] for i in leaves(integers(pack[v][0], q.ids)))
    roles = {k: sorted(arms[k] & keep) for k in COLUMNS}
    ensure(
        tuple(len(roles[k]) for k in COLUMNS) == values[:4] and prod(values[:4]) == sum(values[4:]),
        "locus coverage mismatch",
    )
    result = {
        "panel": panel,
        "gene": gene,
        "selected": selected,
        "sources": [pack[v][1] for v in shared],
        "integers": dict(zip((*COLUMNS, *SIGNALS), values)),
        "quartets": sum(values[4:]),
    }
    if show_material:
        result["material"] = roles
    if choice is not None or result["quartets"]:
        tips = choice if choice is not None else tuple(roles[k][0] for k in COLUMNS)
        ensure(
            len(tips) == 4 and all(t in roles[k] for k, t in zip(COLUMNS, tips)),
            "not an ordered quartet from this panel",
        )
        ids = {str(t).encode(): t for t in tips}
        trees = {}
        for v in shared:
            quartet = integers(pack[v][0], ids)
            d = direction(distances(quartet), *tips)
            if v == selected:
                ensure(values[4 + d] > 0, "impossible witness")
            trees[v] = {"tree": encode(quartet), "direction": SIGNALS[d]}
        result["example"] = {"material": {k: q.pairs[t] for k, t in zip(COLUMNS, tips)}, "trees": trees}
    return result


def query(topic=None, panel=None, gene=None, quartet=None, material=False, details=False):
    ensure(not panel or panel in LAYERS, "unknown panel")
    ensure(not (quartet or material) or gene, "select a locus")
    ensure(not gene or panel and topic and topic.startswith("g33-"), "select a question and --panel")
    if topic is None:
        ensure(not panel and not details, "supply a node or test")
        return json.loads(source(RESULTS, "summary.json").read_bytes())
    test = topic.startswith("g33-")
    cases = [r for r in table(RESULTS, "conditions") if (r["test"] if test else r["node"]) == topic]
    candidates = {r["node"] for r in cases} if test else {topic}
    decisions = [r for r in table(RESULTS, "decisions") if r["node"] in candidates]
    ensure(candidates and {r["node"] for r in decisions} == candidates, "unknown candidate or question")
    relevant = {r["test"] for r in cases}
    result = {
        "edition": VERSION,
        "decisions": decisions,
        "by_release": [r for r in table(RESULTS, "scopes") if r["node"] in candidates],
    }
    if not cases:
        return result
    if panel:
        band = panel[1]
        cases = [r for r in cases if r["early"] == band]
    result["positions"] = cases
    if test or details or panel:
        result["profiles"] = [
            r
            for r in table(PROFILES, "scores")
            if r["test"] in relevant and (not panel or r["panel"] == panel)
        ]
        result["prior_G33"] = [
            r
            for r in table(G33 / "counts", "panels")
            if r["test"] in relevant and r["window"] in ("M", "N")
        ]
    if gene:
        result["locus"] = example(panel, topic, gene, quartet, material)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("topic", nargs="?", help="G10 node or G33 question")
    p.add_argument("--panel", choices=LAYERS)
    p.add_argument("--gene")
    p.add_argument("--quartet", type=int, nargs=4, metavar=("X", "Z", "Y", "D"))
    p.add_argument("--material", action="store_true", help="show all visible G10 IDs per arm")
    p.add_argument("--details", action="store_true", help="include all question profiles for a node")
    p.add_argument("--check", action="store_true", help="regrade from the eight count panels")
    p.add_argument(
        "--recount", action="store_true", help="also regenerate panels from published trees (C++17)"
    )
    p.add_argument("--g33", type=Path, help="optionally check nesting in the G33 pair transcript")
    a = p.parse_args()
    try:
        if a.check or a.recount:
            ensure(
                not any((a.topic, a.panel, a.gene, a.quartet, a.material, a.details)),
                "choose check or query",
            )
            if a.recount:
                early_windows.regenerate()
            early_profiles.run(g33=a.g33)
            early_decisions.run()
            early_members.run()
            print(VERSION, "verified")
        else:
            ensure(not a.g33, "use --check with --g33")
            print(
                json.dumps(
                    query(a.topic, a.panel, a.gene, a.quartet, a.material, a.details),
                    ensure_ascii=False,
                    indent=2,
                )
            )
    except ValueError as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
