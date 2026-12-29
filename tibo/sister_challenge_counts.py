"""G53. Keep fixed G10 partitions separate from cross-panel marker coverage."""

import argparse
import gzip
import json
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from itertools import product
from math import prod
from pathlib import Path

from .benchmark import deliver
from .published_panels import numerical
from .systematics import ROOT, dump, ensure, rows

HOME = ROOT / "study/g53"
COUNTS = HOME / "counts"
VERSION = "g20261227.53"
INPUT = ROOT / "study/g27/g23/inputs"
PANELS = ("loci", "z24-loci", "z24-retained", "z24-contracted", "z24-raw")
SCOPES = ("full", "unit", "runs", "paired", "paired_runs")
Y = ("all", "y0", "y1", "y2")
W = ("C", "D0", "D")
ROLES = ("X", "y0", "y1", "y2", "Z", "C", "D0", "Dr")
KEY = ["panel", "scope", "y", "outer"]
HEADER = KEY + ["position", "locus", "nx", "ny", "nz", "nw", "A", "B", "C", "U"]


def scopes(p):
    return SCOPES if p == "loci" else SCOPES[1:] if p == "z24-loci" else SCOPES[1:3]


def tests():
    for p in PANELS:
        for s, y, w in product(scopes(p), Y, W):
            yield p, s, y, w


def assign():
    """Obtain exact G10 sides without reference to any observed locus direction."""
    child = defaultdict(set)
    leaves = {}
    for r in rows(INPUT / "scaffold.tsv.gz"):
        i = int(r["node"][5:])
        if r["parent"]:
            child[int(r["parent"][5:])].add(i)
        if r["sample"]:
            leaves[i] = int(r["left"])
    full = set(leaves.values())
    ensure(len(full) == len(leaves) == 20475 and full == set(range(1, 20476)), "Kew interval")
    ensure(
        child[32808] == {32809, 33324}
        and child[33324] == {33325, 33620}
        and child[33620] == {33621, 35946}
        and leaves[35946] == 17413,
        "focal clade changed",
    )

    def below(i):
        if i in leaves:
            return {leaves[i]}
        ensure(len(child[i]) == 2, "nonbinary G10")
        return set().union(*(below(j) for j in child[i]))

    y = []
    for a, b in ((35761, 33679), (33679, 33677), (33677, 33621)):
        ensure(a in child[b] and len(child[b]) == 2, "Y path")
        y.append(below(next(iter(child[b] - {a}))))
    x = below(35761)
    ensure(set().union(*y) == below(33621) - x, "Y decomposition")
    groups = x, *y, below(35946), below(33325), below(32809), full - below(32808)
    roles = {tip: k for k, members in zip(ROLES, groups, strict=True) for tip in members}
    ensure(set(roles) == full and sum(map(len, groups)) == len(full), "incomplete partition")
    return roles


def registration():
    roles = assign()
    match = defaultdict(dict)
    for r in rows(INPUT / "matching.tsv.gz"):
        if r["peer"] == "nuclear":
            m = match[r["policy"]]
            a, b = int(r["left"]), int(r["right"])
            ensure(a not in m and a in roles and b > 0, "duplicate mapping")
            m[a] = b
    unit, runs = match["same_unit"], match["literal_runs"]
    ensure(
        len(unit) == len(set(unit.values())) == 8124
        and len(runs) == 7273
        and unit[17413] == runs[17413] == 674,
        "mapping changed",
    )
    records = {
        (r["study"], int(r["tip"])): r["record"]
        for r in rows(ROOT / "study/voucher2/incidence.tsv.gz")
    }
    catalog = json.loads(gzip.decompress((ROOT / "site/data/catalog.json.gz").read_bytes()))["rows"]
    values = {r[0]: {s.strip() for s in r[10].split(",") if s.strip()} for r in catalog}
    expected = {}
    for a, b in unit.items():
        v = values[records["kew4", a]]
        if (
            v
            and v == values[records["nuclear", b]]
            and all(re.fullmatch(r"[DES]RR[0-9]+", s) for s in v)
        ):
            expected[a] = b
    ensure(expected == runs, "G27 run predicate")
    stats = {}
    for k, tips, frozen in zip(
        ("full", "unit", "runs"),
        (roles, unit, runs),
        ((93, 1070, 1, 148, 258, 19163), (31, 405, 1, 33, 86, 7654), (29, 375, 1, 33, 86, 6835)),
        strict=True,
    ):
        sizes = Counter(roles[a] for a in tips)
        stats[k] = dict(sizes)
        ensure(
            (
                sizes["X"],
                sum(sizes[y] for y in Y[1:]),
                sizes["Z"],
                sizes["C"],
                sizes["D0"],
                sizes["D0"] + sizes["Dr"],
            )
            == frozen,
            "changed group sizes",
        )
    data = []
    for a in sorted(roles):
        b = unit.get(a)
        data.append(
            {
                "kew": a,
                "z24": b or "",
                "role": roles[a],
                "runs": int(a in runs),
                "left_record": records["kew4", a],
                "right_record": records["nuclear", b] if b else "",
            }
        )
    return data, stats


def check_locus(cells):
    """A restriction may remove U. A contraction may create it."""

    def subset(x, y):
        ensure(all(i <= j for i, j in zip(x, y, strict=True)), "non-nested counts")

    for key, v in cells.items():
        p, s, y, w = key
        ensure(
            len(v) == 8 and min(v) >= 0 and v[2] <= 1 and prod(v[:4]) == sum(v[4:]),
            "invalid integer cell",
        )
        if y == "all":
            parts = [cells[p, s, k, w] for k in Y[1:]]
            for j, total in enumerate(v):
                col = [row[j] for row in parts]
                ensure((col == [total] * 3) if j in (0, 2, 3) else sum(col) == total, "Y identity")
        if w == "D0":
            subset(v, cells[p, s, y, "D"])
        if s.startswith("paired"):
            ensure(v[:4] == cells["loci", s, y, w][:4], "paired coverage")
            subset(v, cells[p, "unit" if s == "paired" else "runs", y, w])
        if s.endswith("runs"):
            subset(v, cells[p, "paired" if s == "paired_runs" else "unit", y, w])
        if p == "loci" and s == "unit":
            subset(v, cells[p, "full", y, w])
        if s in ("unit", "runs"):
            narrow = {"z24-loci": "z24-contracted", "z24-retained": "z24-raw"}
            if p in narrow:
                subset(v, cells[narrow[p], s, y, w])
            plain = {"z24-loci": "z24-retained", "z24-contracted": "z24-raw"}
            if p in plain:
                raw = cells[plain[p], s, y, w]
                ensure(v[:4] == raw[:4] and v[-1] >= raw[-1], "non-contracting U")
                subset(v[4:-1], raw[4:-1])


def calculate(registry, aligned, n):
    with tempfile.TemporaryDirectory() as tmp, tempfile.TemporaryFile() as src:
        exe = Path(tmp) / "sister"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-Wall",
                "-Wextra",
                "-pedantic",
                "-std=c++17",
                str(ROOT / "tools/sister_challenge.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        src.write(f"{len(registry)} {n}\n".encode("ascii"))
        for r in registry:
            key = r["kew"], r["z24"] or 0, ROLES.index(r["role"]) + 1, r["runs"]
            src.write((" ".join(map(str, key)) + "\n").encode("ascii"))
        loci = []
        for group in aligned:
            marker = group[0][0]
            ensure(len(group) == len(PANELS) and all(r[0] == marker for r in group), "marker order")
            loci.append(marker)
            for _, raw in group:
                src.write(raw + b"\n")
        ensure(len(loci) == len(set(loci)) == n, "panel extent")
        src.seek(0)
        result = subprocess.run([str(exe)], stdin=src, stdout=subprocess.PIPE, check=True)
        lines = iter(result.stdout.splitlines())
        order = tuple(tests())
        by_key = {key: [] for key in order}
        for position, locus in enumerate(loci):
            cells = {k: tuple(map(int, next(lines).split())) for k in order}
            check_locus(cells)
            for k, v in cells.items():
                by_key[k].append(dict(zip(HEADER, (*k, position, locus, *v), strict=True)))
        ensure(next(lines, None) is None, "trailing integer rows")
        return [r for k in order for r in by_key[k]]


def run(trees, out=None):
    registry, stats = registration()
    aligned = zip(*(numerical(trees, p) for p in PANELS), strict=True)
    ledger = calculate(registry, aligned, 353)
    ensure(len(ledger) == 63540, "G53 extent")
    return deliver(
        out or COUNTS,
        {
            "ledger": ledger,
            "partition": registry,
            "summary.json": dump({"version": VERSION, "groups": stats, "cells": len(ledger)}),
        },
        out is None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trees", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    print(run(**vars(parser.parse_args())))
