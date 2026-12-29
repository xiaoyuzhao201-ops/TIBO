"""Post hoc arithmetic bridge between G10 edge 33621 and G53 Kew observations."""

import argparse
import subprocess
import tempfile
from itertools import product
from math import prod
from pathlib import Path

from tibo.benchmark import deliver
from tibo.early_decisions import source
from tibo.optional_scores import HALVES, classify
from tibo.published_panels import numerical
from tibo.sister_challenge_counts import COUNTS, HOME, W, Y
from tibo.systematics import ROOT, ensure, rows

EDGE = "i10-n33621"
TARGET = HOME / "edge"
REFERENCE = HOME / "g10-reference"


def extract(scores):
    """Copy only the two published statistics used to cross-check this edge."""
    fields = {}
    for name, key in (("quartets", "ordered_counts"), ("evidence", "q_ab")):
        (row,) = (r for r in rows(scores / (name + ".tsv.gz")) if r["node"] == EDGE)
        fields[key] = row[key]
    return {"reference": [{"node": EDGE, **fields}]}


def reference():
    (raw,) = rows(source(REFERENCE, "reference.tsv.gz"))
    ensure(raw["node"] == EDGE, "different G10 reference edge")
    return raw


def generate(trees):
    # C++ bins X, y0, y1, y2, Z, C, D0, Dr become old ordered
    # y2, X, y0, y1, Z, C, D, external respectively.
    registry = {"y2": 1, "X": 2, "y0": 3, "y1": 4, "Z": 5, "C": 6, "D0": 7, "Dr": 7}
    table = {
        int(r["kew"]): registry[r["role"]] for r in rows(COUNTS / "partition.tsv.gz")
    }
    table.update({i: 8 for i in range(20476, 20486)})
    ensure(
        set(table) == set(range(1, 20486)) and table[17413] == 5,
        "Kew diagnostic extent",
    )
    with tempfile.TemporaryDirectory() as tmp, tempfile.TemporaryFile() as src:
        exe = Path(tmp) / "decompose"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                str(ROOT / "tools/sister_challenge.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        src.write(b"20485 353\n")
        for a, k in table.items():
            src.write(f"{a} {a} {k} 1\n".encode("ascii"))
        loci = []
        for gene, tree in numerical(trees, "loci"):
            src.write(tree + b"\n")
            loci.append(gene)
        src.seek(0)
        job = subprocess.run(
            [str(exe), "--g10"], stdin=src, stdout=subprocess.PIPE, check=True
        )
        data = iter(job.stdout.splitlines())
        for gene in loci:
            yield (
                gene,
                {(y, w): tuple(map(int, next(data).split())) for y, w in product(Y, W)},
            )
        ensure(next(data, None) is None, "trailing diagnostic rows")


def arithmetic(cells, arm, external):
    def join(y):
        near = cells[y, "C"]
        far = cells[y, "D" if external else "D0"]
        ensure(near[:3] == far[:3], "nonmatching inner")
        return near[:3] + tuple(a + b for a, b in zip(near[3:], far[3:], strict=True))

    if arm == "rest":
        left, right = join("y1"), join("y2")
        ensure(left[0] == right[0] and left[2:4] == right[2:4], "nonmatching wings")
        return (
            left[0],
            left[1] + right[1],
            *left[2:4],
            *(a + b for a, b in zip(left[4:], right[4:], strict=True)),
        )
    return join("all" if arm == "all" else "y0")


def decompose(trees):
    raw = reference()
    old = [tuple(map(int, x.split(","))) for x in raw["ordered_counts"].split(";")]
    native = [
        r
        for r in rows(COUNTS / "ledger.tsv.gz")
        if r["panel"] == "loci"
        and r["scope"] == "full"
        and r["y"] == "y2"
        and r["outer"] in ("C", "D")
    ]
    ensure(len(native) == 706 and len(old) == 353, "input size")
    evidence = []
    tests = {(arm, ext): [] for arm, ext in product(("all", "X", "rest"), (1, 0))}
    for i, ((gene, cells), previous) in enumerate(
        zip(generate(trees), old, strict=True)
    ):
        values = {k: arithmetic(cells, *k) for k in tests}
        ensure(values["all", 1] == (*previous, 0), "G10 score mismatch")
        for w, r in zip(("C", "D0"), (native[i], native[i + 353]), strict=True):
            x, y, z, d, A, B, C, U = (
                int(r[k]) for k in ["nx", "ny", "nz", "nw", "A", "B", "C", "U"]
            )
            ensure(
                r["locus"] == gene and cells["y0", w] == (y, x, z, d, A, C, B, U),
                "Kew old/New overlap",
            )
        for (arm, ext), entries in tests.items():
            v = values[arm, ext]
            ensure(min(v) >= 0 and prod(v[:4]) == sum(v[4:]), "G10 product")
            if arm == "all":
                ensure(
                    all(
                        v[k] == values["X", ext][k] + values["rest", ext][k]
                        for k in (1, 4, 5, 6, 7)
                    ),
                    "partition",
                )
            if ext:
                ensure(
                    all(x >= y for x, y in zip(v, values[arm, 0], strict=True)),
                    "external monotonicity",
                )
            if sum(v[4:]):
                entries.append((i, gene, v[4:]))
            evidence.append(
                {
                    "position": i,
                    "locus": gene,
                    "arm": arm,
                    "external": ext,
                    **dict(
                        zip(["a", "b", "c", "d", "ab", "ac", "bc", "u"], v, strict=True)
                    ),
                }
            )
    summaries = []
    for (arm, ext), entries in tests.items():
        _, parts = classify(entries)
        for part, grade in zip(HALVES, parts, strict=True):
            summaries.append({"arm": arm, "external": ext, "subset": part, **grade})
    ensure(
        summaries[0]["mean_A"] == raw["q_ab"],
        "G10 equal-marker mean",
    )
    return {"cells": evidence, "scores": summaries}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--trees", type=Path)
    mode.add_argument(
        "--scores",
        type=Path,
        help="verify the published extract against full G10 scores",
    )
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.scores:
        print(deliver(a.out or REFERENCE, extract(a.scores), a.out is None))
    else:
        print(deliver(a.out or TARGET, decompose(a.trees), a.out is None))
