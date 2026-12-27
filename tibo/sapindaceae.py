"""G30. Query published Sapindaceae comparisons or replay them on the released trees."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

from .benchmark import deliver
from .quartet_rows import direction
from .sap_source import INPUTS, POLICIES, VERSION, collect
from .sap_test import (
    AXES,
    NODE_IDS,
    OUTCOMES,
    RESULTS,
    ZONES,
    Plan,
    panels,
    results,
    votes,
)
from .systematics import dump, ensure, rows


def explain(members):
    """Follow a quartet to its exact projected rows, including every no-data case."""
    entries = defaultdict(lambda: {k: [] for k in (*OUTCOMES, "absent")})
    for source, ordinal, locus, dist, present in panels():
        sample = locus if locus else ordinal
        field = OUTCOMES[direction(dist, *members)] if present.issuperset(members) else "absent"
        entries[source][field].append(int(sample))
    out = {}
    for key, counts in entries.items():
        counts4 = tuple(len(counts[q]) for q in OUTCOMES)
        judgment = votes(
            tuple(int(i == j) for i in range(4)) for j, c in enumerate(counts4) for _ in range(c)
        )
        out[key] = {
            "numbering": "locus" if key.startswith(("kew", "z24")) else "row",
            "votes": judgment,
            "counts": counts4,
            "groups": counts,
        }
    return out


def query(node, branch=None, policy="same_unit", zone="C", quartet=None):
    ensure(
        zone in ZONES and zone != "D114", "D114 is an invalid projection, see independent/invalid.tsv"
    )
    plan = Plan()
    requests = [
        r
        for r in plan.requests
        if r["node"] == node
        and r["policy"] == policy
        and r["zone"] == zone
        and (branch is None or r["branch"] == branch)
    ]
    ensure(requests, "no such registered comparison")
    selected = {r["id"]: r for r in requests}
    out = []
    if quartet:
        ensure(len(requests) == 1, "choose one branch with --branch")
        ensure(
            len(quartet) == 4
            and all(i in s for i, s in zip(quartet, plan.axes[requests[0]["id"]], strict=True)),
            "wrong X, Z, Y or D for this comparison",
        )
    for k, r in selected.items():

        def matching(table, key=k):
            return [record for record in rows(RESULTS / table) if record["id"] == key]

        detail = {
            "condition": r,
            "regions": {a: sorted(group) for a, group in zip(AXES, plan.axes[k], strict=True)},
            "weights": matching("weights.tsv.gz"),
            "coverage": matching("coverage.tsv"),
        }
        if r["primary"]:
            detail["material_deletions"] = matching("withdrawals.tsv")
        if quartet:
            detail["quartet"] = {"xzyd": list(quartet), "observations": explain(quartet)}
        out.append(detail)
    return {
        "version": VERSION,
        "node": node,
        "impact": [r for r in rows(RESULTS / "impact.tsv") if r["node"] == node],
        "comparisons": out,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group(required=True)
    m.add_argument("--verify", action="store_true")
    m.add_argument("--build", type=Path, metavar="NEW_RESULTS")
    m.add_argument("--summary", action="store_true")
    m.add_argument("node", nargs="?")
    p.add_argument("--branch")
    p.add_argument("--policy", choices=POLICIES)
    p.add_argument("--zone", choices=[z for z in ZONES if z != "D114"])
    p.add_argument("--quartet", nargs=4, type=int, metavar=("X", "Z", "Y", "D"))
    p.add_argument("--sources", type=Path, help="folder with the pinned author and ENA files")
    p.add_argument("--sequence-manifest", type=Path, help="Kew 4.0 metadata table")
    p.add_argument("--trees", type=Path, help="numeric tree release data directory")
    args = p.parse_args()
    source = (args.sources, args.sequence_manifest, args.trees)
    if any(source) and not (all(source) and args.verify):
        p.error("source checks need --verify --sources --sequence-manifest --trees together")
    if any((args.branch, args.policy, args.zone, args.quartet)) and not args.node:
        p.error("supply a node for this query")
    if args.build or args.verify:
        if all(source):
            deliver(INPUTS, collect(*source), True)
            print(VERSION, "pinned sources, matches and numerical tree projections verified")
        tables = results()
        deliver(args.build or RESULTS, tables, args.verify)
        summary = json.loads(tables["summary.json"])
        print(
            VERSION,
            summary["comparisons_checked"],
            "reviewer cells and",
            summary["raw_quartets_checked"],
            "quartet distributions matched",
        )
        if not all(source):
            print(
                "Replayed the public projections. External metadata and full source files were not rechecked."
            )
    elif args.summary:
        print((RESULTS / "summary.json").read_text(), end="")
    else:
        if args.node not in NODE_IDS:
            p.error("expected one of " + ", ".join(NODE_IDS))
        try:
            result = query(
                args.node, args.branch, args.policy or "same_unit", args.zone or "C", args.quartet
            )
        except ValueError as err:
            p.error(str(err))
        print(dump(result), end="")


if __name__ == "__main__":
    main()
