"""G64. Replay complete G40/G41 blocks before extracting residual endpoints."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import CELL, COLUMNS, compile_counter, ledger, submit
from .boundary_input import STUDY, Design
from .early_decisions import source
from .sensitivity_counts import Alternate
from .systematics import GEN, ensure, rows

HOME = STUDY / "g64"
PANELS = ("z24-loci", "z24-retained", "z24-contracted", "z24-raw")


def registered_samples(home):
    """Use public source extracts, additionally checking the complete table if available."""
    data = {r["sample"]: r for r in rows(source(home / "registration", "samples.tsv"))}
    original = GEN / "nuclear_samples.tsv.gz"
    if original.is_file():
        selected = {
            r["sample"]: {k: r[k] for k in data[r["sample"]]}
            for r in rows(original)
            if r["sample"] in data
        }
        ensure(data == selected, "different nuclear registration")
    return data


def residual():
    for r in rows(source(STUDY / "g61/results", "edges.tsv.gz")):
        if r["mask"] == "7" and r["window"] == "base_A" and r["change"] == "same":
            yield r


def replay(trees):
    wanted = set()
    for r in residual():
        for prefix in ("", "other_"):
            n, b, a = (r[prefix + k] for k in ("node", "block", "action"))
            wanted.add((n, b, "I" if a == "in" else "O"))
    d = Design()
    d.panel_map = {**d.panel_map, **Alternate.panel_map}
    d.candidates = {
        k: v for k, v in d.candidates.items() if k in {w[0] for w in wanted}
    }
    expected, cells, checked = {}, [], []
    for g in ("g40", "g41"):
        for r in rows(STUDY / g / "independent/ledger.tsv.gz"):
            if r["node"] in d.candidates and r["panel"] in PANELS:
                expected[r["panel"], r["node"], r["question"]] = r
    loci = [
        r["locus"]
        for r in rows(source(STUDY / "g40/counts", "markers.tsv.gz"))
        if r["panel"] == PANELS[0]
    ]

    def collect(panel, node, question, samples, genes, raw):
        row = ledger(node, panel, question, len(samples), raw)
        ensure(
            row == expected.pop((panel, node, question)), "independent ledger mismatch"
        )
        checked.append(row)
        for col, (unit, (record, tip)) in enumerate(samples.items()):
            block = d.block[unit]
            if (node, block, question) not in wanted:
                continue
            for pos, gene in enumerate(genes):
                values = CELL.unpack_from(raw, (pos * len(samples) + col) * CELL.size)
                cells.append(
                    dict(
                        panel=panel,
                        node=node,
                        block=block,
                        question=question,
                        unit=unit,
                        record=record,
                        tip=tip,
                        position=pos,
                        locus=gene,
                        **dict(zip(COLUMNS, values, strict=True)),
                    )
                )

    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "counter"
        compile_counter(exe)
        for p in PANELS:
            ensure(submit(exe, d, trees, p, collect) == loci, "different marker order")
    ensure(not expected and len(loci) == len(set(loci)) == 353, "incomplete replay")
    return {"cells": cells, "ledger": checked}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(deliver(args.out or HOME / "counts", replay(args.trees), args.out is None))
