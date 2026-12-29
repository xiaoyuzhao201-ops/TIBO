"""Independent G40 mandatory-split grading from a checked integer tape."""

import argparse
import csv
import gzip
import json
import runpy
import struct
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
audit = SimpleNamespace(**runpy.run_path(str(HERE / "audit.py")))
require, rows, writer = audit.require, audit.rows, audit.writer
PROFILE = "node panel question unit record tip n vote n0 half0 n1 half1"
BLOCK = "layer node block split_in split_out all_in all_out"
CODES = {b"A": "A", b"B": "B", b"C": "C", b"M": "missing", b"S": "single", b"-": "mixed"}
ANSWER = struct.Struct("<HcHcHc")


def exact(data, width, j, half, n):
    """Only used when the certified interval touches the strict-majority boundary."""
    vectors = []
    for i in range(len(data) // (audit.CELL.size * width)):
        if half is not None and i % 2 != half:
            continue
        v = audit.CELL.unpack_from(data, (i * width + j) * audit.CELL.size)[4:]
        if sum(v):
            vectors.append(v)
    require(len(vectors) == n and n >= 2, "incorrect measured count in fallback")
    for k in range(3):
        shares = [Fraction(v[k], sum(v)) for v in vectors]
        if 2 * (sum(shares) - max(shares)) > n - 1:
            return "ABC"[k]
    return "mixed"


def responses(job, data, width, loci, question, stats):
    require(len(data) == width * loci * audit.CELL.size and width > 0, "bad tape dimensions")
    job.stdin.write(f"{width} {loci} {int(question == 'I')}\n".encode("ascii"))
    job.stdin.write(data)
    job.stdin.flush()
    result = job.stdout.read(ANSWER.size * width)
    require(len(result) == ANSWER.size * width, "incomplete score reply")
    for j, row in enumerate(ANSWER.iter_unpack(result)):
        columns = []
        for h, half in enumerate((None, 0, 1)):
            n, code = row[h * 2 : h * 2 + 2]
            if code == b"?":
                value = exact(data, width, j, half, n)
                stats["rational_fallback"] += 1
            else:
                value = CODES[code]
            columns.extend((n, value))
        require(columns[0] == columns[2] + columns[4], "split coverage")
        yield tuple(columns)


def read_panel(cells, panel, expected, chosen, extras):
    """Check identity, member-ordered payload and byte boundaries before scoring."""
    file = cells / (panel + ".bin.gz")
    with (cells / (panel + ".tsv")).open(encoding="ascii") as index, file.open("rb") as tape:
        positions = csv.DictReader(index, delimiter="\t")
        for node, layers in chosen.items():
            units = sorted(set.union(*layers.values()) & extras.keys())
            for q in audit.QUESTIONS:
                ref = expected.pop((node, panel, q))
                record = next(positions)
                offset, size = int(record.pop("offset")), int(record.pop("bytes"))
                require(
                    record == ref and len(units) == int(ref["units"]), f"ledger mismatch {record}"
                )
                require(
                    tape.tell() == offset and size >= 0 and bool(size) == bool(units), "index range"
                )
                body = tape.read(size)
                data = gzip.decompress(body) if body else b""
                loci = int(ref["loci"])
                require(
                    len(body) == size
                    and len(data) == len(units) * loci * audit.CELL.size
                    and sha256(data).hexdigest() == ref["sha256"],
                    f"wrong cell contents {panel} {node} {q}",
                )
                if units:
                    yield node, q, units, loci, data
        require(next(positions, None) is None and not tape.read(1), "trailing index/data")


def compile_counter(counter):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(HERE / "score.cpp"),
            "-o",
            str(counter),
        ],
        check=True,
    )


def profiles(study, cells, panels, ledger, chosen, extras, stats):
    material = {
        (r["study"], int(r["tip"])): r["record"] for r in rows(study / "voucher2/incidence.tsv.gz")
    }
    expected = {(r["node"], r["panel"], r["question"]): r for r in rows(ledger)}
    require(len(expected) == len(chosen) * len(panels) * 2, "missing ledger blocks")
    with tempfile.TemporaryDirectory() as tmp:
        counter = Path(tmp) / "score"
        compile_counter(counter)
        with subprocess.Popen([str(counter)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            try:
                for panel, peer in panels.items():
                    counts = stats[panel] = Counter()
                    for node, q, units, loci, data in read_panel(
                        cells, panel, expected, chosen, extras[peer]
                    ):
                        scores = responses(job, data, len(units), loci, q, counts)
                        for unit, ans in zip(units, scores, strict=True):
                            tip = extras[peer][unit]
                            counts["cells"] += loci
                            counts["profiles"] += 1
                            counts[q + "_" + ans[1]] += 1
                            yield node, panel, q, unit, material[peer, tip], tip, *ans
                    print(panel, dict(counts), flush=True)
            finally:
                job.stdin.close()
            require(not job.stdout.read(1) and job.wait() == 0 and not expected, "excess data")


def flags(q, v, even, odd):
    if v not in ("B", "C"):
        return 0
    return (1 if q == "I" else 2) * (5 if v == even == odd else 4)


def initial(chosen, blocks):
    return {
        (layer, node, blocks[u]): 0
        for node, layers in chosen.items()
        for layer, units in layers.items()
        for u in units
    }


def add(states, row, chosen, blocks):
    node, _, q, u = row[:4]
    bits = flags(q, row[7], row[9], row[11])
    if bits:
        for layer, units in chosen[node].items():
            if u in units:
                states[layer, node, blocks[u]] |= bits


def write_blocks(states, output):
    counts = Counter()
    with writer(output, BLOCK) as put:
        for (layer, node, block), value in sorted(states.items()):
            counts[layer + "_" + str(value)] += 1
            put((layer, node, block, *((value >> j) & 1 for j in range(4))))
    return counts


def run(study, cells, ledger, out):
    blocks, _, extras, _ = audit.registration(study)
    chosen, _ = audit.roles(study, blocks)
    states = initial(chosen, blocks)
    out.mkdir(exist_ok=False, parents=True)
    stats = {}
    with writer(out / "profiles.tsv.gz", PROFILE) as put:
        for row in profiles(study, cells, audit.PANELS, ledger, chosen, extras, stats):
            put(row)
            add(states, row, chosen, blocks)
    require(sum(k["profiles"] for k in stats.values()) == 319462 and len(states) == 152733, "scope")
    stats["masks"] = write_blocks(states, out / "blocks.tsv.gz")
    (out / "scores.json").write_text(
        json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


def compare(one, two, fields, nkey):
    columns = fields.split()
    # Matching order is common for the largest tables. Compare them in
    # chunks first, using explicit key agreement for different row orders.
    header = ("\t".join(columns) + "\n").encode("ascii")
    with gzip.open(one, "rb") as left, gzip.open(two, "rb") as right:
        if left.readline() == right.readline() == header:
            count = 0
            while True:
                buf = left.read(1 << 20)
                if buf != right.read(1 << 20):
                    break
                if not buf:
                    return count
                count += buf.count(b"\n")

    def read(path):
        for r in rows(path):
            yield tuple(r[k] for k in columns[:nkey]), tuple(r[k] for k in columns[nkey:])

    lookup = {}
    for k, v in read(one):
        require(k not in lookup, "duplicate independent row")
        lookup[k] = v
    count = len(lookup)
    for k, v in read(two):
        if lookup.pop(k, None) != v:
            raise ValueError(f"primary row disagreement {k} {v}")
    require(not lookup, "missing primary rows")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=Path("study"))
    parser.add_argument("--cells", type=Path)
    parser.add_argument("--ledger", type=Path, default=HERE / "ledger.tsv.gz")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    if bool(args.cells) != bool(args.out) or not (args.cells or args.compare):
        parser.error("pass --cells and --out together, or --compare")
    if args.out:
        run(args.study, args.cells, args.ledger, args.out)
    if args.compare:
        for name, cols, n in (("profiles.tsv.gz", PROFILE, 4), ("blocks.tsv.gz", BLOCK, 3)):
            print(name, compare((args.out or HERE) / name, args.compare / name, cols, n))


if __name__ == "__main__":
    main()
