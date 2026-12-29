"""G39. Count both necessary splits, compare every cell, and emit a G40-compatible ledger."""

import argparse
import gzip
import io
import subprocess
from hashlib import sha256
from math import prod
from pathlib import Path
from struct import Struct
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .optional_input import (
    AUDIT,
    HOME,
    LIMITS,
    NODE,
    PANELS,
    PRIMARY,
    ROOT,
    Design,
    base,
    peer,
)
from .published_panels import PANELS as SOURCES
from .published_panels import numerical
from .systematics import ensure, rows, tsv

CELL = Struct("<4H4Q")
HEADER = b"node\tpanel\tquestion\tunit\trecord\ttip\tlocus\tx\tz\ty\td\txz\txy\tyz\tu\n"
DIGEST = "bd0c21157bd02bed24e8ac46bb1cf11043405982666f691c147f5ce206066de0"
COUNTS = HOME / "counts"


def line(*values):
    return (" ".join(map(str, values)) + "\n").encode("ascii")


def plan(n, samples, questions, genes):
    yield line(n, len(samples), len(questions), genes)
    yield line(*(i for _, i in samples.values()))
    for q, colours in questions.items():
        yield line(int(q.startswith("I")))
        for arm in colours:
            yield line(len(arm), *sorted(arm))


def compile_worker(exe):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(ROOT / "tools/optional_counts.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def recompute(exe, trees, panel, samples, questions):
    source = base(panel)
    manifest = trees / source / "manifest.tsv"
    n = SOURCES[source]["loci"]
    with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
        try:
            job.stdin.writelines(plan(LIMITS[peer(panel)], samples, questions, n))
            for (gene, tree), row in zip(numerical(trees, source), rows(manifest), strict=True):
                ensure(gene == row["locus"], "marker order differs from original manifest")
                job.stdin.write(tree + b"\n")
                job.stdin.flush()
                output = {}
                for q in questions:
                    size = len(samples) * CELL.size
                    buf = job.stdout.read(size)
                    ensure(len(buf) == size, f"short reply {panel} {gene} {q}")
                    output[q] = buf
                yield gene, output
        finally:
            job.stdin.close()
        ensure(not job.stdout.read(1) and job.wait() == 0, "G39 counter failed")


def check_cell(q, cell):
    ensure(
        len(cell) == 8
        and min(cell) >= 0
        and cell[2 if q.startswith("I") else 0] <= 1
        and sum(cell[4:]) == prod(cell[:4]),
        "bad G39 denominator or candidate multiplicity",
    )


def archived(f, digest, panel, samples, questions):
    """Read the independent tip-ordered table; re-key each question by unit."""
    covered = set()
    for _ in range(SOURCES[base(panel)]["loci"]):
        marker = None
        expected = {}
        for q in questions:
            parsed = {}
            for _ in samples:
                raw = f.readline()
                digest.update(raw)
                head = raw.decode("ascii").rstrip("\n").split("\t")
                node, p, test, u, record, tip, locus = head[:7]
                if marker is None:
                    marker = locus
                ensure(
                    (node, p, test, marker) == (NODE, panel, q, locus)
                    and u not in parsed
                    and samples.get(u) == (record, int(tip)),
                    "G39 independent cell key",
                )
                values = tuple(map(int, head[7:]))
                check_cell(q, values)
                parsed[u] = CELL.pack(*values)
            expected[q] = b"".join(parsed[u] for u in samples)
        ensure(marker and marker not in covered, "repeated G39 marker")
        covered.add(marker)
        yield marker, expected


def compare(panel, locus, samples, computed, expected):
    ensure(computed.keys() == expected.keys(), "different query lists")
    for q in expected:
        if computed[q] != expected[q]:
            for u, a, b in zip(
                samples, CELL.iter_unpack(computed[q]), CELL.iter_unpack(expected[q]), strict=True
            ):
                ensure(a == b, f"G39 disagreement {panel} {locus} {q} {u}: {a} versus {b}")
            raise ValueError("unequal G39 buffers")


def check_markers(panel, samples, fresh, reference):
    for (marker, actual), (m, expected) in zip(fresh, reference, strict=True):
        ensure(marker == m, f"different G39 marker {panel} {marker} {m}")
        compare(panel, marker, samples, actual, expected)
        yield marker, actual


def cells(design, exe=None, trees=None):
    """Panel, original locus, then question and ascending tbu. Check before yielding."""
    with gzip.open(AUDIT / "cells.tsv.gz", "rb") as f:
        ensure(f.readline() == HEADER, "different independent schema")
        digest = sha256(HEADER)
        for panel in PANELS:
            samples, questions = design.samples(panel), design.questions(panel)
            reference = archived(f, digest, panel, samples, questions)
            if exe is None:
                yield panel, reference
            else:
                fresh = recompute(exe, trees, panel, samples, questions)
                yield panel, check_markers(panel, samples, fresh, reference)
        ensure(not f.read(1) and digest.hexdigest() == DIGEST, "independent cells changed")


def ledger(panel, q, n, h):
    return {
        "node": NODE,
        "panel": panel,
        "question": q,
        "units": n,
        "loci": SOURCES[base(panel)]["loci"],
        "sha256": h.hexdigest(),
    }


def outputs(design, exe=None, trees=None):
    table = io.StringIO()
    table.write(HEADER.decode("ascii"))
    primary, all_rows, markers, partitions = [], [], [], []
    n = n_main = 0
    for panel, groups in cells(design, exe, trees):
        samples = design.samples(panel)
        hashes = {q: sha256() for q in design.questions(panel)}
        for i, (gene, qs) in enumerate(groups):
            markers.append({"panel": panel, "position": i, "locus": gene})
            for q, buf in qs.items():
                n += len(samples)
                hashes[q].update(buf)
                if q in ("O", "I") and panel in PRIMARY:
                    n_main += len(samples)
                    for (unit, (record, tip)), cell in zip(
                        samples.items(), CELL.iter_unpack(buf), strict=True
                    ):
                        row = (NODE, panel, q, unit, record, tip, gene, *cell)
                        table.write("\t".join(map(str, row)) + "\n")
        for q, h in hashes.items():
            r = ledger(panel, q, len(samples), h)
            all_rows.append(r)
            if q in ("O", "I") and panel in PRIMARY:
                primary.append(r)
    for panel in (*PANELS, "chen-loci"):
        left, right, c, d, near = design.zones(panel)
        for side, tips in zip(
            ("L", "R", "C", "D", "Dstar"), (left, right, c, d, near), strict=True
        ):
            partitions.append(
                {
                    "panel": panel,
                    "side": side,
                    "n": len(tips),
                    "tips": ",".join(map(str, sorted(tips))),
                }
            )
    for q in ("O", "I"):
        primary.append(ledger("chen-loci", q, 0, sha256()))
    ensure((n, n_main) == (848790, 117108), "incomplete G39 recount")
    return {
        "primary.tsv.gz": table.getvalue(),
        "ledger.tsv": tsv(primary),
        "all.tsv": tsv(all_rows),
        "markers": markers,
        "zones": partitions,
    }


def run(trees=None, out=None):
    with TemporaryDirectory() as tmp:
        exe = None
        if trees is not None:
            exe = Path(tmp) / "count"
            compile_worker(exe)
        tables = outputs(Design(), exe, trees)
        return deliver(out or COUNTS, tables, out is None)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--trees", type=Path, help="recount all 848,790 cells from the numeric tree archive"
    )
    p.add_argument(
        "--out", type=Path, help="new output directory, default verifies the published files"
    )
    args = p.parse_args()
    print(run(args.trees, args.out))
