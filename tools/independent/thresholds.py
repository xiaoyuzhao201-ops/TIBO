"""Certify robust majorities with enclosing integers and exact fractions on the boundary.

G27 and the baseline editions, all three post-registration stages, diagnostic
panels, nearest-exterior controls, odd and even loci. No floating point is used
to choose directions. Run from the public repository.
"""

import argparse
import csv
import gzip
import json
import struct
import sys
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from tibo.systematics import check_file, dump, ensure, tsv

STUDY = ROOT / "study"
NEW = STUDY / "g27"
NAMES = ("xz", "xy", "yz")
CELL = struct.Struct("<4H4Q")
SCALE = 1 << 64


def read(folder, table):
    with gzip.open(folder / (table + ".tsv.gz"), "rt", encoding="ascii") as f:
        yield from csv.DictReader(f, delimiter="\t")


def exact(pairs, code):
    rates = [Fraction(cell[code], q) for cell, q in pairs]
    return (sum(rates) - max(rates)) / (len(pairs) - 1)


def judge(pairs):
    """Quantize downward. Every n-1 element mean has error in [0, 1 / SCALE)."""
    n = len(pairs)
    if n < 2:
        return ("missing" if not n else "single"), []
    limit = (n - 1) * (SCALE // 2)
    confirmed = []
    boundary = []
    for axis, name in enumerate(NAMES, 4):
        terms = [(cell[axis] << 64) // q for cell, q in pairs]
        least = sum(terms) - max(terms)
        if least > limit:
            confirmed.append(name)
        elif least + (n - 1) > limit:
            rate = exact(pairs, axis)
            boundary.append((name, rate))
            if rate > Fraction(1, 2):
                confirmed.append(name)
    ensure(len(confirmed) <= 1, "incompatible majorities")
    return (confirmed[0] if confirmed else "mixed"), boundary


def audit_panel(output, counts, record, series, info):
    even, odd = [], []
    for i, cell in series:
        q = prod(cell[:4])
        ensure(q == sum(cell[4:]) and min(cell) >= 0, "invalid row")
        if q:
            (odd if i % 2 else even).append((cell, q))
    for view, col, items in [
        ("vote", "usable", even + odd),
        ("half0", "n0", even),
        ("half1", "n1", odd),
    ]:
        verdict, check = judge(items)
        ensure(
            verdict == record[view] and len(items) == int(record[col]),
            "different direction or coverage",
        )
        counts[view, verdict] += 1
        for k, rate in check:
            output.append(
                dict(
                    **info,
                    part=view,
                    usable=len(items),
                    direction=k,
                    numerator=rate.numerator,
                    denominator=rate.denominator,
                    verdict=verdict,
                )
            )
    # Separately look for a published decimal rounded to one half.
    displayed = [
        k for k in NAMES if record["min_" + k] and Fraction(record["min_" + k]) == Fraction(1, 2)
    ]
    if displayed:
        counts["shown", "any"] += 1
        for name in displayed:
            value = exact(even + odd, 4 + NAMES.index(name))
            counts["shown", "exact" if value == Fraction(1, 2) else "rounded"] += 1


def read_trial(folder, meta):
    name = meta["file"]
    ensure(name == Path(name).name and name.endswith(".bin.gz"), "not a transcript")
    with gzip.open(folder / name) as f:
        x = f.read()
    ensure(len(x) == meta["bytes"] and sha256(x).hexdigest() == meta["sha256"], "cell digest")
    return x


def control_rows(name, full, a, b, ab):
    if name.startswith("only_") or name == "rest":
        for i, (u, v, w, z) in enumerate(zip(full, a, b, ab, strict=True)):
            ensure(u[:3] == v[:3] == w[:3] == z[:3], "incorrect interior regions")
            if name == "rest":
                tail = tuple(u[j] - v[j] - w[j] + z[j] for j in range(3, 8))
            else:
                src = v if name == "only_a" else w
                tail = tuple(src[j] - z[j] for j in range(3, 8))
            yield i, u[:3] + tail
    else:
        source = {
            "base_on_a": full,
            "base_on_b": full,
            "base_shared": full,
            "a_shared": a,
            "b_shared": b,
        }[name]
        for i, (u, v) in enumerate(zip(a, b, strict=True)):
            if not all(u[:4]) and name != "base_on_b":
                continue
            if not all(v[:4]) and name != "base_on_a":
                continue
            yield i, source[i]


def phase(tag, stage, folder, edges):
    root = (NEW if tag == "new" else STUDY) / stage
    ledger = folder / "trials.json"
    versions = json.loads((NEW / "transcripts.json").read_text())
    ensure(check_file(ledger) == versions[stage][tag], "unexpected input")
    spec = json.loads(ledger.read_text())
    ensure(spec["inputs"] == check_file(root / "inputs/manifest.json"), "wrong input ledger")
    records = {(r["test"], r["profile"], r["side"]): r for r in read(root / "results", "evidence")}
    counts = Counter()
    queries = 0
    main = {}
    for row in spec["trials"]:
        data = read_trial(folder, row)
        sides = ("left", "right") if row["side"] == "pair" else (row["side"],)
        width = len(row["tests"]) * len(sides) * CELL.size
        ensure(len(data) == width * len(row["loci"]), "alignment")
        for j, k in enumerate(row["tests"]):
            for i, side in enumerate(sides):
                start = (j * len(sides) + i) * CELL.size
                seq = (CELL.unpack_from(data, t) for t in range(start, len(data), width))
                info = {
                    "version": tag,
                    "stage": stage,
                    "source": k,
                    "profile": row["profile"],
                    "side": side,
                }
                r = records.pop((k, row["profile"], side))
                audit_panel(edges, counts, r, enumerate(seq), info)
                queries += 1
                if stage == "g25":
                    main[k, side] = data, start, width
    ensure(not records, "omitted query")
    controls = 0
    if stage == "g25":
        by_context = {}
        for r in read(root / "inputs", "contexts"):
            names = tuple(r[k] for k in ("base", "a", "b", "common"))
            context = "ctx-" + sha256("|".join(names).encode()).hexdigest()[:20]
            ensure(by_context.setdefault(context, names) == names, "context collision")
        cache = None
        for r in read(root / "results", "controls"):
            context, side = r["context"], r["side"]
            if cache != (context, side):
                cache = context, side
                arms = []
                for trial in by_context[context]:
                    block, start, width = main[trial, side]
                    arms.append([CELL.unpack_from(block, p) for p in range(start, len(block), width)])
            info = {
                "version": tag,
                "stage": stage,
                "source": context,
                "profile": r["view"],
                "side": side,
            }
            audit_panel(edges, counts, r, control_rows(r["view"], *arms), info)
            controls += 1
        ensure(controls == 45536, "missing controls")
    item = {
        "panels": queries,
        "controls": controls,
        "results": {
            k: {b: n for (a, b), n in sorted(counts.items()) if a == k}
            for k in ("vote", "half0", "half1", "shown")
        },
    }
    print(tag, stage, queries, controls, item["results"]["shown"], flush=True)
    return item


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells", type=Path, required=True)
    ap.add_argument("--previous", type=Path, nargs=3, required=True)
    ap.add_argument(
        "--out", type=Path, help="write into a fresh directory, otherwise compare the archive"
    )
    args = ap.parse_args()
    edges = []
    stats = {}
    for tag in ("old", "new"):
        stats[tag] = {}
        for s, older in zip(("g23", "g24", "g25"), args.previous, strict=True):
            stats[tag][s] = phase(tag, s, older if tag == "old" else args.cells / s, edges)
    stats["boundaries"] = len(edges)
    ensure(
        all(
            2 * r["numerator"] == r["denominator"]
            or r["verdict"] != "mixed"
            or 2 * r["numerator"] < r["denominator"]
            for r in edges
        ),
        "tie decision",
    )
    output = {"thresholds.json": dump(stats), "boundaries.tsv": tsv(edges)}
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for k, v in output.items():
        if args.out:
            (args.out / k).write_text(v, encoding="utf-8")
        else:
            ensure((NEW / "exact" / k).read_bytes() == v.encode(), "different result " + k)
    print(len(edges), "near-boundary full and half panels checked by rational arithmetic")


if __name__ == "__main__":
    main()
