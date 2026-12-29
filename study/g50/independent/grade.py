"""G50. Independent per-marker four-way profile digests, original and common coverage."""

import argparse
import csv
import gzip
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from struct import Struct

from tibo.early_decisions import source
from tibo.systematics import tsv

from .count import CELL, HERE, QUESTIONS, compile_cpp, panels, require, rows

CODES = {b"A": "A", b"B": "B", b"C": "C", b"M": "missing", b"S": "single", b"-": "mixed"}
RESULT = Struct("<HcHcHc")


def exact(data, width, j, view, part, n):
    raw = data[view % 2]
    shares = []
    for i in range(len(raw) // (width * CELL.size)):
        if part and i % 2 != part - 1:
            continue
        offset = (i * width + j) * CELL.size
        votes = CELL.unpack_from(raw, offset)[4:]
        den = sum(votes)
        if not den or view >= 2 and not sum(CELL.unpack_from(data[1 - view % 2], offset)[4:]):
            continue
        shares.append((den, votes))
    require(len(shares) == n and n >= 2, "ambiguous grade coverage")
    for d, letter in enumerate("ABC"):
        values = [Fraction(v[d], den) for den, v in shares]
        if 2 * (sum(values) - max(values)) > n - 1:
            return letter
    return "mixed"


def grades(job, width, n_loci, data, stats):
    require(
        len(data) == 2 and all(len(v) == width * n_loci * CELL.size for v in data),
        "paired tape dimensions",
    )
    job.stdin.write(f"{width} {n_loci}\n".encode("ascii"))
    for raw in data:
        job.stdin.write(raw)
    job.stdin.flush()
    reply = job.stdout.read(4 * width * RESULT.size)
    require(len(reply) == 4 * width * RESULT.size, "short paired profile reply")
    for index, record in enumerate(RESULT.iter_unpack(reply)):
        j, view = divmod(index, 4)
        row = []
        for part in range(3):
            n, code = record[2 * part : 2 * part + 2]
            if code == b"?":
                ans = exact(data, width, j, view, part, n)
                stats["fallback"] += 1
            else:
                ans = CODES[code]
            row.extend((n, ans))
        require(row[0] == row[2] + row[4], "half counts")
        if view == 2:
            common = row[::2]
        elif view == 3:
            require(row[::2] == common, "paired dimensions")
        yield tuple(row)


def read_cells(tape, index, expected, node, p, q, width):
    entry = next(index)
    ref = expected.pop((node, p, q))
    start = int(entry.pop("offset"))
    size = int(entry.pop("bytes"))
    require(
        entry == ref
        and width == int(ref["units"])
        and tape.tell() == start
        and bool(width) == bool(size)
        and size >= 0,
        "inconsistent integer index",
    )
    raw = tape.read(size)
    require(len(raw) == size, "truncated source block")
    data = gzip.decompress(raw) if raw else b""
    n = int(ref["loci"])
    require(
        len(data) == width * n * CELL.size and sha256(data).hexdigest() == ref["sha256"],
        "G50 independent cell mismatch",
    )
    return data, n


def compute(folder, job):
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(HERE / "ledger.tsv.gz")}
    require(len(expected) == 35970, "bad independent ledger")
    for p, _, cases, _, _ in panels():
        digest = sha256()
        stats = Counter()
        with (
            (folder / (p + ".tsv")).open(encoding="ascii", newline="") as header,
            (folder / (p + ".bin.gz")).open("rb") as tape,
        ):
            index = csv.DictReader(header, delimiter="\t")
            for node, (_, _, _, units) in cases.items():
                width = len(units)
                data = []
                for q in QUESTIONS:
                    block, n = read_cells(tape, index, expected, node, p, q, width)
                    data.append(block)
                    del block
                if not width:
                    continue
                for row in grades(job, width, n, data, stats):
                    digest.update(("\t".join(map(str, row)) + "\n").encode("ascii"))
                    stats["rows"] += 1
            require(next(index, None) is None and not tape.read(1), "excess tape or index")
        print(p, dict(stats), flush=True)
        yield {"panel": p, "rows": stats["rows"], "sha256": digest.hexdigest()}
    require(not expected, "missing score block")


def run(cells=None, out=None):
    path = HERE / "grades.tsv"
    if cells:
        with tempfile.TemporaryDirectory() as tmp:
            counter = Path(tmp) / "grade"
            compile_cpp("grade", counter)
            with subprocess.Popen(
                [str(counter)], stdin=subprocess.PIPE, stdout=subprocess.PIPE
            ) as job:
                try:
                    data = tsv(compute(cells, job)).encode("ascii")
                finally:
                    job.stdin.close()
                require(not job.stdout.read(1) and job.wait() == 0, "grading failed")
        if out is not None:
            with out.open("xb") as dst:
                dst.write(data)
        else:
            require(data == path.read_bytes(), "independent grade digest changed")
    else:
        require(out is None, "integer tape required")
        data = path.read_bytes()
        print("Comparing published digests only.")
    require(
        gzip.decompress(source(HERE.parent / "scores", "grades.tsv.gz").read_bytes()) == data,
        "different anchor profile results",
    )
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=Path)
    parser.add_argument("--out", type=Path)
    run(**vars(parser.parse_args()))
