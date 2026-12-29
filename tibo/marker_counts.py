"""G47. Regrade each omission from the G40 integer tape, retaining sparse differences."""

import argparse
import subprocess
from collections import Counter
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .boundary_counts import CELL, COLUMNS, walk
from .boundary_counts import COUNTS as ORIGINAL
from .boundary_input import ROOT, SOURCES, STUDY, Design
from .boundary_scores import checked_ledger, read_profiles
from .early_decisions import source
from .systematics import dump, ensure, rows

HOME = STUDY / "g47"
COUNTS = HOME / "counts"
VERSION = "g20261227.47"
CODES = {"0": "missing", "1": "single", "M": "mixed", "A": "A", "B": "B", "C": "C"}
VOTES = ("vote", "half0", "half1")


def compile_worker(exe):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(ROOT / "tools/marker_counts.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def locate(raw, width, j, i):
    return CELL.unpack_from(raw, (i * width + j) * CELL.size)


def explicit(entries):
    """Exact fallback. One common denominator and two largest shares, counting ties."""
    scale = lcm(*(sum(v) for _, v in entries))
    weighted = {i: tuple((scale // sum(v)) * x for x in v[:3]) for i, v in entries}
    ensure(len(weighted) == len(entries), "repeated G47 marker")

    def part(condition):
        values = [r for i, r in weighted.items() if condition(i)]
        n = len(values)
        table = []
        for k in range(3):
            col = sorted((r[k] for r in values), reverse=True)
            a, b = (col + [0, 0])[:2]
            table.append((sum(col), a, b))

        def grade(v=None):
            size = n - int(v is not None)
            if size < 2:
                return str(size)
            for k, (total, a, b) in enumerate(table):
                contribution = v[k] if v is not None else 0
                maximum = b if v is not None and contribution == a else a
                if 2 * (total - contribution - maximum) > (size - 1) * scale:
                    return "ABC"[k]
            return "M"

        return grade

    pick = [part(lambda i: True), part(lambda i: i % 2 == 0), part(lambda i: i % 2 == 1)]
    base = "".join(f() for f in pick)
    changes = {}
    for i, v in weighted.items():
        k = 1 + i % 2
        after = list(base)
        after[0] = pick[0](v)
        after[k] = pick[k](v)
        code = "".join(after)
        if code != base:
            changes[i] = code
    return base, changes


def resolve(raw, width, loci, j, line):
    n, n0, n1, initial, unsettled, num, *deltas = line.decode("ascii").split()
    n, n0, n1, unsettled, num = map(int, (n, n0, n1, unsettled, num))
    ensure(
        n == n0 + n1
        and 0 <= n <= loci
        and 0 <= n0 <= (loci + 1) // 2
        and 0 <= n1 <= loci // 2
        and len(initial) == 3
        and unsettled >= 0
        and len(deltas) == 2 * num,
        "bad profile size",
    )
    if unsettled:
        ensure(not num, "unsettled stream contains provisional changes")
        measured = [(i, v) for i in range(loci) if sum(v := locate(raw, width, j, i)[4:])]
        ensure(n == len(measured) and n1 == sum(i % 2 for i, _ in measured), "fallback dimensions")
        base, changed = explicit(measured)
        ensure(
            all(a in ("?", b) for a, b in zip(initial, base, strict=True)),
            "disagreement with bounds",
        )
    else:
        base = initial
        changed = {int(i): c for i, c in zip(deltas[::2], deltas[1::2], strict=True)}
        ensure(len(changed) == num and list(changed) == sorted(changed), "omission order")
    for i, code in changed.items():
        ensure(
            0 <= i < loci
            and len(code) == 3
            and all(c in CODES for c in code)
            and code != base
            and code[2 - i % 2] == base[2 - i % 2],
            "unknown or unchanged grade",
        )
    return (n, CODES[base[0]], n0, CODES[base[1]], n1, CODES[base[2]]), changed, unsettled


def block(job, width, loci, question, raw):
    ensure(len(raw) == width * loci * CELL.size and question in ("O", "I"), "bad tape shape")
    if not width:
        return
    job.stdin.write(f"{width} {loci} {int(question == 'I')}\n".encode("ascii"))
    job.stdin.write(raw)
    job.stdin.flush()
    for j in range(width):
        yield resolve(raw, width, loci, j, job.stdout.readline())


def coverage(job, loci):
    job.stdin.write(f"0 {loci} 0\n".encode("ascii"))
    job.stdin.flush()
    values = [list(map(int, job.stdout.readline().split())) for _ in range(2)]
    ensure(all(len(v) == loci for v in values), "missing panel coverage")
    return values


def marker_order():
    genes = {p: [] for p in SOURCES}
    for r in rows(source(ORIGINAL, "markers.tsv.gz")):
        lst = genes[r["panel"]]
        ensure(len(lst) == int(r["position"]), "marker sequence changed")
        lst.append(r["locus"])
    return genes


def scan(directory, job):
    d = Design()
    ledger = checked_ledger()
    old = iter(read_profiles())
    order = marker_order()
    output, positions, fallback = [], [], []
    info = {}
    for panel, markers in order.items():
        loci = len(markers)
        changes = Counter()
        counts = Counter()
        for row, samples, genes, raw in walk(directory, d, panel, ledger):
            node, q = row["node"], row["question"]
            ledger.pop((node, panel, q))
            ensure(genes == markers, "wrong G40 marker identities")
            width = len(samples)
            counts["profiles"] += width
            counts["cells"] += width * loci
            stream = block(job, width, loci, q, raw)
            for j, ((u, (record, tip)), (base, changed, uncertain)) in enumerate(
                zip(samples.items(), stream, strict=True)
            ):
                key = {"panel": panel, "node": node, "unit": u, "question": q}
                ensure(
                    next(old, None) == (node, panel, q, u, record, tip, *base),
                    "different G40 baseline",
                )
                counts["measured_" + q] += base[0]
                if uncertain:
                    fallback.append(
                        {
                            **key,
                            "uncertain": uncertain,
                            "measured": base[0],
                            "changes": len(changed),
                        }
                    )
                    counts["fallback"] += 1
                    counts["unsettled"] += uncertain
                for i, code in changed.items():
                    cell = locate(raw, width, j, i)
                    ensure(sum(cell[4:]) > 0, "unmeasured locus changed a vote")
                    output.append(
                        {
                            **key,
                            "position": i,
                            **dict(zip(COLUMNS, cell, strict=True)),
                            **{k: CODES[c] for k, c in zip(VOTES, code, strict=True)},
                        }
                    )
                    changes[q, i] += 1
                    counts["changed_" + q] += 1
        outside, inside = coverage(job, loci)
        ensure(
            counts["profiles"] % 2 == 0
            and counts["measured_O"] == sum(outside)
            and counts["measured_I"] == sum(inside),
            "panel totals",
        )
        for i, gene in enumerate(markers):
            positions.append(
                {
                    "panel": panel,
                    "position": i,
                    "locus": gene,
                    "profiles": counts["profiles"],
                    "measured_O": outside[i],
                    "measured_I": inside[i],
                    "changed_O": changes["O", i],
                    "changed_I": changes["I", i],
                }
            )
        info[panel] = dict(counts)
        print(panel, info[panel], flush=True)
    ensure(
        not ledger
        and next(old, None) is None
        and sum(v["profiles"] for v in info.values()) == 319462
        and sum(v["cells"] for v in info.values()) == 118061648,
        "incomplete G40 frame",
    )
    output.sort(key=change_key)
    return output, positions, fallback, info


def change_key(row):
    return (
        tuple(SOURCES).index(row["panel"]),
        int(row["position"]),
        row["node"],
        row["unit"],
        ("O", "I").index(row["question"]),
    )


def run(cells, out=None):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "markers"
        compile_worker(exe)
        with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
            try:
                output, positions, fallback, info = scan(cells, job)
            finally:
                job.stdin.close()
            ensure(not job.stdout.read(1) and job.wait() == 0, "unused output or failed counter")
    tables = {
        "affected": output,
        "markers": positions,
        "summary.json": dump({"version": VERSION, "by_panel": info}),
    }
    if fallback:
        tables["fallback"] = fallback
    return deliver(out or COUNTS, tables, out is None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", required=True, type=Path)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
