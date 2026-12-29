"""Track all Z24 decreases in unresolved counts when *both* leaves and splits change."""

import argparse
import csv
import json
import runpy
import sys
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
base = SimpleNamespace(**runpy.run_path(str(HERE / "check.py")))
g, a = base.g, base.a
GROUP = base.s.SETS["z24"]


def explain(cells):
    raw, contracted, retained, main = cells
    before, after = sum(raw[4:]), sum(main[4:])
    a.require(
        raw[:4] == contracted[:4] and retained[:4] == main[:4],
        "unequal dimensions of paired samples",
    )
    a.require(
        raw[7] > main[7] >= retained[7] and contracted[7] >= max(raw[7], main[7]),
        "invalid U transition",
    )
    a.require(
        before > after and before == sum(contracted[4:]) and after == sum(retained[4:]),
        "not a leaf loss",
    )
    return (
        before,
        after,
        raw[7],
        contracted[7],
        retained[7],
        main[7],
        raw[7] - retained[7],
        main[7] - retained[7],
        "missing"
        if not after
        else "smaller_fraction"
        if raw[7] * after > main[7] * before
        else "equal_fraction"
        if raw[7] * after == main[7] * before
        else "larger_fraction",
    )


def run(study, primary, alternate, monotonicity, out):
    a.require(sys.byteorder == "little", "expected little-endian cells")
    blocks, _, extras, _ = a.registration(study)
    chosen, _ = a.roles(study, blocks)
    records = {
        int(r["tip"]): r["record"]
        for r in a.rows(study / "voucher2/incidence.tsv.gz")
        if r["study"] == "nuclear"
    }
    required = Counter(
        {
            (r["question"], r["locus"]): int(r["down_U"])
            for r in a.rows(monotonicity)
            if r["kind"] == "both"
        }
    )
    markers = [
        r["locus"] for r in a.rows(study / "g40/counts/markers.tsv.gz") if r["panel"] == "z24-loci"
    ]
    positions = {
        q: [(i, gene) for i, gene in enumerate(markers) if required[q, gene]] for q in a.QUESTIONS
    }
    expected = {
        (r["node"], r["panel"], r["question"]): r
        for run in ("g40", "g41")
        for r in a.rows(study / run / "independent/ledger.tsv.gz")
        if r["panel"] in GROUP
    }
    streams = [
        g.read_panel(
            primary if p == "z24-loci" else alternate, p, expected, chosen, extras["nuclear"]
        )
        for p in GROUP
    ]
    out.mkdir(parents=True, exist_ok=False)
    seen = Counter()
    summary = Counter()
    nodes = set()
    materials = set()
    with (out / "decreases.tsv").open("x", encoding="ascii", newline="") as f:
        put = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        header = "node question unit record tip locus before after raw_U contracted_U retained_U main_U removed gained status"
        put(header.split())
        for pack in zip(*streams, strict=True):
            node, q, units, n, _ = pack[0]
            a.require(
                n == len(markers) and all(r[:4] == pack[0][:4] for r in pack),
                "unequal registration",
            )
            first, last = memoryview(pack[0][4]).cast("Q"), memoryview(pack[3][4]).cast("Q")
            for i, gene in positions[q]:
                start, end = i * len(units) * 5, (i + 1) * len(units) * 5
                for j, (before, after) in enumerate(
                    zip(first[start + 4 : end : 5], last[start + 4 : end : 5], strict=True)
                ):
                    if before <= after:
                        continue
                    cells = [a.CELL.unpack_from(p[4], (start + 5 * j) * 8) for p in pack]
                    result = explain(cells)
                    u = units[j]
                    tip = extras["nuclear"][u]
                    put((node, q, u, records[tip], tip, gene, *result))
                    seen[q, gene] += 1
                    summary[result[-1]] += 1
                    summary[q] += 1
                    nodes.add(node)
                    materials.add(u)
    a.require(not expected and seen == required, "unreconciled unresolved cells")
    summary.update(
        {
            "nodes": len(nodes),
            "units": len(materials),
            "loci": len({k[1] for k in seen}),
            "rows": sum(seen.values()),
        }
    )
    (out / "decrease_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=Path("study"))
    p.add_argument("--primary", type=Path, required=True)
    p.add_argument("--alternate", type=Path, required=True)
    p.add_argument("--monotonicity", type=Path, default=HERE / "monotonicity.tsv.gz")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    run(args.study, args.primary, args.alternate, args.monotonicity, args.out)
