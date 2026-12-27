"""G32. Inspect the two Maundia accession substitutions and their matched controls."""

import argparse
import json
from pathlib import Path

from .benchmark import deliver
from .exchange_results import products
from .kew3 import HOME, INPUTS, RESULTS, VERSION, catalog, produce
from .paired_trees import ARMS, NODES, PANEL, Q1, Regions, inputs
from .systematics import dump, ensure, rows


def query(node, locus=None, reference=None):
    ensure(node in NODES, "expected i10-n00092 or i10-n00094")
    key = str(locus) if locus is not None else None
    if key:
        ensure(key in {name for _, name in catalog()}, "unknown locus")
    plan = Regions()
    refs = [list(plan.ordinal(plan.zones[k])) for k in ARMS[node]]
    if reference is not None:
        ensure(
            len(reference) == 3 and all(x in group for x, group in zip(reference, refs, strict=True)),
            "reference triple is not registered for this candidate",
        )

    def select(path, fields=True, shared=False):
        for row in rows(path):
            if fields and row["node"] != node:
                continue
            if shared and key and row["gene"] != key:
                continue
            yield row

    meta = json.loads((RESULTS / "summary.json").read_text())
    r = {
        "version": VERSION,
        "node": node,
        "focal_codes": {"S": "SRR18139173", "E": "ERR4180185"},
        "focal_axis": "A" if node == Q1 else "C",
        "reference_left": refs,
        "status": meta["decisions"][node],
        "conditions": list(select(RESULTS / "conditional.tsv")),
        "visibility": list(select(RESULTS / "focus.tsv")),
        "all_reference_pairs": meta["all_pairs"],
    }
    if key:
        r["locus"] = key
        r["individual"] = list(select(RESULTS / "individual.tsv.gz", True, True))
        r["matched"] = list(select(RESULTS / "swaps.tsv.gz", True, True))
        r["dual"] = [
            row
            for row in select(RESULTS / "dual.tsv.gz", False, True)
            if row["panel"] == ("B_C" if node == Q1 else "B1_B2")
        ]
        r["pairs"] = list(select(RESULTS / "allpairs.tsv.gz", False, True))
        r["side_branches"] = list(select(HOME / "broad/path.tsv.gz", False, True))
    if reference:
        r["triple"] = reference
        label = ",".join(map(str, reference))
        r["fixed_summary"] = [
            row for row in select(RESULTS / "references.tsv.gz") if row["reference"] == label
        ]
    if key or reference:
        r["observations"] = [
            row
            for row in select(RESULTS / "fixed.tsv.gz", True, True)
            if not reference or [int(row[f"r{i}"]) for i in (1, 2, 3)] == list(reference)
        ]
    return r


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("node", nargs="?")
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--build", type=Path, metavar="NEW_DIRECTORY")
    mode.add_argument("--summary", action="store_true")
    p.add_argument("--locus", help="Kew Gene_ID or species for the aggregate tree")
    p.add_argument("--reference", type=int, nargs=3, metavar=("FIRST", "SECOND", "THIRD"))
    p.add_argument("--kew3", type=Path, help="original, pinned Kew 3.0 folder")
    p.add_argument("--trees", type=Path, help="G24 numeric tree archive data directory")
    args = p.parse_args()
    if (args.kew3 or args.trees) and not args.verify:
        p.error("raw checks require --verify")
    if not args.node and (args.locus is not None or args.reference):
        p.error("a locus or reference query requires one node")
    if args.verify or args.build:
        if args.kew3:
            produce(args.kew3, PANEL, True)
            print("Kew 3.0 source trees and registration verified", flush=True)
        if args.trees:
            deliver(INPUTS, inputs(args.trees), True)
            print("Kew 4.0 local projections verified", flush=True)
        deliver(args.build or RESULTS, products(progress=True), args.verify)
        print(
            VERSION,
            "all 353 locus views, 66 common, aggregate tree, 102 reference triples and independent tables checked",
        )
        if not (args.kew3 and args.trees):
            print("Replayed numeric trees. Supply --kew3 and --trees to verify both source inputs.")
    elif args.summary:
        print((RESULTS / "summary.json").read_text(), end="")
    else:
        try:
            result = query(args.node, args.locus, args.reference)
        except ValueError as e:
            p.error(str(e))
        print(dump(result), end="")


if __name__ == "__main__":
    main()
