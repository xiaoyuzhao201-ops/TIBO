"""G37. Reconstruct every native and shared Kew profile on the fixed 2,837 questions."""

import argparse
import gzip
import json
from hashlib import sha256
from math import prod
from pathlib import Path

from .benchmark import deliver
from .challenge import read_transcript
from .early_counts import CELLS, COLUMNS, G33, SIGNALS, versions
from .early_kew import GENES, INPUTS
from .early_windows import BANDS, CELL, COUNTS, HOME, LAYERS, VERSION
from .exterior import split_exterior
from .grass_counts import margins, unpack
from .grass_result import ROLES
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv
from .window_counts import exact

PROFILES = HOME / "profiles"
QUESTIONS = G33 / "inputs"
DEFINITIONS = ("published", "candidates", "cases", "tests", "matrix")


def load_scope():
    verify_files(QUESTIONS, tuple(n + ".tsv.gz" for n in DEFINITIONS) + ("summary.json", "source.json"))
    tests = {r["test"]: tuple(int(r[k]) for k in COLUMNS) for r in rows(QUESTIONS / "tests.tsv.gz")}
    cases = list(rows(QUESTIONS / "cases.tsv.gz"))
    ensure(
        len(tests) == 2837
        and len(cases) == 1064
        and {r[c] for c in ROLES for r in cases if r[c]} == tests.keys(),
        "changed G33 question set",
    )
    return tests, cases


def manifest(tests):
    m = json.loads((COUNTS / "manifest.json").read_bytes())
    ensure(
        m["inputs"] == check_file(INPUTS / "manifest.json")
        and m["queries"] == check_file(QUESTIONS / "manifest.json")
        and m["version"] == VERSION
        and m["genes"] == GENES
        and m["tests"] == list(tests)
        and m["format"] == CELL.format
        and m["columns"] == [*COLUMNS, "xz", "xy", "yz", "unresolved"]
        and set(m["files"]) == set(LAYERS),
        "changed integer panel",
    )
    return m["files"]


def read_panel(key, meta):
    ensure(key in LAYERS, "unknown marker panel")
    with gzip.open(COUNTS / (key + ".bin.gz"), "rb") as f:
        data = f.read()
    ensure(
        len(data) == meta[key]["size"] == 2837 * len(GENES) * CELL.size
        and sha256(data).hexdigest() == meta[key]["sha256"],
        "damaged panel " + key,
    )
    return data


def anchors():
    """The three-way G36 joint cells were calculated by a different tree traversal."""
    verify_files(CELLS, ("summary.json", "windows.tsv.gz"))
    result = {}
    for r in rows(CELLS / "windows.tsv.gz"):
        band = r["mode"]
        if band in BANDS:
            key = band, r["gene"], r["test"]
            sizes = tuple(int(r[k]) for k in COLUMNS)
            counts = unpack({**r, "cells": r["counts"]}, 3)
            result[key] = [sizes + t for t in margins(counts, 3)]
    ensure(len(result) == 2 * 50 * len(GENES), "incomplete earlier checks")
    return result


def recover_pair(directory, tests):
    if directory is None:
        return None
    info = json.loads((G33 / "counts/index.json").read_bytes())
    ensure(
        info["tests"] == list(tests)
        and info["loci"] == GENES
        and check_file(directory / "trials.json") == info["trial_sha256"],
        "wrong G33 integers",
    )
    (pair,) = [r for r in info["trials"] if r["side"] == "pair"]
    return read_transcript(directory, pair)


def indices(cases, tests):
    order = {k: i for i, k in enumerate(tests)}
    return sorted({tuple(order.get(r[s], -1) for s in ROLES) for r in cases})


def within(child, parent):
    return all(x <= y for x, y in zip(child, parent, strict=True))


def audit(raw, tests, configs, band, ref, pair):
    """Check nested counts and all exterior partitions, even on incomplete questions."""
    keys = list(tests)
    focus = [(j, k) for j, k in enumerate(keys) if (band, GENES[0], k) in ref]
    size = len(keys) * CELL.size
    maxima = tuple(tests.values())
    ensure(len(focus) == 50, "partial G36 overlap")
    for i, gene in enumerate(GENES):
        start = i * size
        blocks = [list(CELL.iter_unpack(memoryview(d)[start : start + size])) for d in raw]
        _, old, k3, k4 = blocks
        for j, k in focus:
            ensure([old[j], k3[j], k4[j]] == ref.pop((band, gene, k)), "wrong G36 margins")
        for j, (n, o, a, b) in enumerate(zip(*blocks, strict=True)):
            ensure(
                within(n[:4], maxima[j]) and within(o, n) and o[:4] == a[:4] == b[:4],
                "inconsistent projection",
            )
            if pair is not None:
                offset = 2 * (start + j * CELL.size)
                # G33 stores 4.0 first. The K3 and K4 restrictions cannot add a vote.
                ensure(
                    within(b, CELL.unpack_from(pair, offset))
                    and within(a, CELL.unpack_from(pair, offset + CELL.size)),
                    "exceeds G33 matched panel",
                )
        for part in blocks:
            for base, a, b, c in configs:
                full = part[base]
                overlap = part[c] if c >= 0 else full[:3] + (0,) * 5
                split_exterior(full, part[a], part[b], overlap)


def scores(panel, data, tests, empty):
    total = []
    stride = len(tests) * CELL.size
    absent = set(empty)
    for j, k in enumerate(tests):
        measured = []
        for i, gene in enumerate(GENES):
            r = CELL.unpack_from(data, i * stride + j * CELL.size)
            n = prod(r[:4])
            ensure(n == sum(r[4:]) and (gene not in absent or not any(r)), "invalid marker counts")
            if n:
                measured.append((i, r[4:]))
        grade = exact(measured)[0]
        total.append(dict(panel=panel, test=k, **grade))
    return total


def run(folder=PROFILES, verify=True, g33=None):
    tests, cases = load_scope()
    files = manifest(tests)
    ref = anchors()
    pair = recover_pair(g33, tests)
    config = indices(cases, tests)
    data = []
    totals = []
    for band in BANDS:
        keys = ["n" + band[0]] + ["m" + band + "_" + v[0] for v in versions(band)]
        group = [read_panel(k, files) for k in keys]
        audit(group, tests, config, band, ref, pair)
        for key, body in zip(keys, group, strict=True):
            votes = scores(key, body, tests, files[key]["empty"])
            data.extend(votes)
            n = sum(v["usable"] for v in votes)
            sums = {
                c: sum(v["count_" + ("unresolved" if c == "u" else c)] for v in votes) for c in SIGNALS
            }
            totals.append(
                dict(
                    panel=key,
                    measured=n,
                    quartets=sum(sums.values()),
                    **sums,
                    sha256=files[key]["sha256"],
                )
            )
            print(key, n, flush=True)
        del group, body
    ensure(not ref, "uncompared earlier questions")
    return deliver(
        folder,
        {
            "scores": data,
            "totals.tsv": tsv(totals),
            "summary.json": dump(
                {
                    "edition": VERSION,
                    "panels": LAYERS,
                    "counts": check_file(COUNTS / "manifest.json"),
                    "rows": len(tests) * len(GENES) * len(LAYERS),
                    "scores": len(data),
                    "partitions": len(config),
                    "early_joint_rows": 2 * 50 * len(GENES),
                }
            ),
        },
        verify,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="write to a new folder")
    p.add_argument("--g33", type=Path, help="optional G33 original count directory")
    args = p.parse_args()
    run(args.out or PROFILES, args.out is None, args.g33)
