"""Tabulate tree coverage and locus bounds for all 185 G24 crossed groups."""

import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.benchmark import ARCHIVE, registrations, sources
from tibo.systematics import ensure, rows, tsv


def summaries():
    _, anchor, offsets, _ = sources()
    _, masks = registrations()
    arms = defaultdict(list)
    for r in rows(ARCHIVE / "results/checks.tsv.gz"):
        arms[r["node"]].append(r)
    ev = defaultdict(list)
    for r in rows(ARCHIVE / "results/evidence.tsv.gz"):
        if r["profile"] == "main":
            ev[r["test"]].append(r)
    prior = {r["test"] for r in rows(ARCHIVE / "inputs/comparisons.tsv.gz") if r["prior"]}
    for d in rows(ARCHIVE / "results/decisions.tsv.gz"):
        if d["kew"] != "crossed":
            continue
        node = d["node"]
        group = anchor.masks[offsets[node]]
        trials = arms.pop(node)
        row = {
            "node": node,
            "id": d["id"],
            "members": group.bit_count(),
            "same_unit": (group & masks["nuclear", "same_unit"]).bit_count(),
            "same_runs": (group & masks["nuclear", "literal_runs"]).bit_count(),
        }
        row.update(
            {
                k: d[k]
                for k in (
                    "rivals",
                    "projected",
                    "runs",
                    "full_support",
                    "full_counter",
                    "peer_counter",
                    "main",
                    "raw_mask",
                    "raw",
                    "halves",
                    "g11",
                    "g11_pass",
                    "g23_working",
                    "g23_strict",
                    "working",
                    "strict",
                    "reason",
                )
            }
        )
        row["branches"] = ",".join(t["branch"] for t in trials)
        for kind in ("full", "unit", "runs"):
            ids = {r[kind] for r in trials if r[kind]}
            panels = [p for i in sorted(ids) for p in ev[i]]
            ensure(len(panels) == len(ids) * (1 if kind == "full" else 2), "missing panel")
            row[kind + "_tests"] = len(ids)
            row[kind + "_repeated"] = len(ids & prior)
            row[kind + "_min_loci"] = min((int(r["usable"]) for r in panels), default="")
            values = [r["min_xz"] for r in panels if r["min_xz"]]
            row[kind + "_min_xz"] = (
                min(values, key=float) if values and len(values) == len(panels) else ""
            )
        yield row
    ensure(not arms, "unknown queries")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", type=Path, help="new file, never overwrites")
    args = p.parse_args()
    result = tsv(summaries())
    if args.write:
        with args.write.open("x", encoding="utf-8") as f:
            f.write(result)
    else:
        ensure(result == (ARCHIVE / "disputed.tsv").read_text(encoding="utf-8"), "case table mismatch")
        print(len(result.splitlines()) - 1, "crossed G24 groups checked")
