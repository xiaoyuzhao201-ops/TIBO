"""G58. Reconstruct both reference withdrawals on current, alternate and old numeric trees."""

import argparse
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from math import prod
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .boundary_input import Design
from .kew3 import bridge, release_rows
from .published_panels import PANELS, numerical
from .seagrass_reference_input import (
    ALTERNATE,
    HOME,
    PANEL,
    PHYL,
    STUDIES,
    STUDY,
    VERSION,
    P,
    Z,
    coverage,
    physical,
    questions,
    trace,
)
from .systematics import dump, ensure, rows

COUNTS = HOME / "counts"
KEY = ["anchor", "node", "panel", "unit", "question"]
BEFORE = ["n1", "n2", "n3", "n4", "A", "B", "C", "U"]
AFTER = ["m1", "m2", "m3", "m4", "a", "b", "c", "u"]
HEAD = KEY + ["position", "locus", "role", "present"] + BEFORE + AFTER
K3 = STUDY / "kew3/numeric"


@dataclass(frozen=True)
class Request:
    anchor: str
    node: str
    unit: str
    q: str
    role: str
    e: tuple
    t: tuple
    pairs: tuple

    def tag(self, panel):
        return (self.anchor, self.node, panel, self.unit, self.q)


def build_request(d, key, mapping, e):
    t, n, u, q = key
    areas = physical(d, n)
    role = areas.get(d.anchor[t], "D") if d.anchor[t] in mapping else "-"
    pair = mapping.get(d.anchor[t], (0, 0))
    records = tuple(
        (a, b, "LRCD".index(areas.get(r, "D")) + 1) for r, (a, b) in sorted(mapping.items())
    )
    return Request(t, n, u, q, role, e, pair, records)


def current(d, qs, panel):
    peer = STUDIES[panel]
    mapping = {r: (i, i) for r, i in d.registered[peer].items()}
    return [
        build_request(d, key, mapping, (d.samples[key[2]][peer][1],) * 2)
        for key in qs
        if peer in d.samples[key[2]]
    ]


def two_releases(d):
    by_left = lambda k: d.tips["kew4"][int(k)]
    old = {by_left(i): j for j, i in bridge().items()}
    peer = {
        by_left(r["left"]): int(r["right"])
        for r in rows(STUDY / "g27/g23/inputs/matching.tsv.gz")
        if r["peer"] == "nuclear" and r["policy"] == "literal_runs"
    }
    same = {k: (old[k], peer[k]) for k in old.keys() & peer.keys()}
    ensure(
        (len(old), len(peer), len(same)) == (7239, 7273, 6765)
        and same[d.anchor[P]] == (7723, 9253),
        "old/current contact",
    )
    return {k: (v, v) for k, v in old.items()}, same


def compile_worker(exe):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-pedantic",
            str(ROOT / "tools/seagrass_reference.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )


def check(test, v):
    present, *values = v
    before, after = values[:8], values[8:]
    for part in (before, after):
        ensure(
            len(part) == 8 and min(part) >= 0 and prod(part[:4]) == sum(part[4:]), "reference cell"
        )
    h = ({"L": 0, "R": 1, "C": 3} if test.q == "I" else {"L": 1, "R": 1, "C": 2, "D": 3}).get(
        test.role
    )
    ensure(present in (0, 1) and (test.role != "-" or not present), "unregistered reference")
    ensure(
        all(
            a - b == present * (h == j)
            for j, (a, b) in enumerate(zip(before[:4], after[:4], strict=True))
        ),
        "wrong arm decrease",
    )
    ensure(all(a >= b for a, b in zip(before[4:], after[4:], strict=True)), "increasing votes")
    if not present or h is None:
        ensure(before == after, "untouched role changed")
    return v


def count(exe, tests, series, panels, n, offset=0):
    paired = len(panels) == 2
    ensure(len(panels) in (1, 2), "input pair")
    with tempfile.TemporaryFile() as f:

        def line(*items):
            f.write((" ".join(map(str, items)) + "\n").encode("ascii"))

        line(n, len(tests), int(paired))
        for r in tests:
            line(int(r.q == "I"), r.e[0], r.t[0], r.e[1], r.t[1], len(r.pairs))
            for reg in r.pairs:
                line(*reg)
        markers = []
        for block in series:
            label = block[0][0]
            ensure(
                len(block) == len(panels) and all(a == label for a, _ in block),
                "inconsistent locus order",
            )
            markers.append(label)
            for _, raw in block:
                f.write(raw + b"\n")
        ensure(len(markers) == len(set(markers)) == n, "marker count")
        f.seek(0)
        output = subprocess.run([str(exe)], stdin=f, stdout=subprocess.PIPE, check=True).stdout
    lines = iter(output.splitlines())
    own = defaultdict(list)
    common = defaultdict(list)
    for position, locus in enumerate(markers, offset):
        for r in tests:
            by_pair = []
            for panel in panels:
                key = r.tag(panel)
                for table in (own, common) if paired else (own,):
                    values = check(r, tuple(map(int, next(lines).split())))
                    entry = dict(zip(HEAD, (*key, position, locus, r.role, *values), strict=True))
                    table[key].append(entry)
                    if table is own:
                        native = values
                    else:
                        ensure(
                            all(x <= y for x, y in zip(values, native, strict=True)),
                            "paired subset",
                        )
                        by_pair.append((*values[:5], *values[9:13]))
            if paired:
                ensure(by_pair[0] == by_pair[1], "common leaf dimensions")
    ensure(next(lines, None) is None, "trailing counts")
    return own, common


def ordered(table):
    return [r for key in sorted(table) for r in table[key]]


def standard(exe, trees, d, qs):
    full = {}
    match = []
    for alt, base in sorted(ALTERNATE.items()):
        tests = current(d, qs, base)
        source = zip(numerical(trees, base), numerical(trees, alt), strict=True)
        native, common = count(exe, tests, source, (base, alt), PANELS[base]["loci"])
        for key, group in native.items():
            ensure(full.setdefault(key, group) == group, "changed main kernel")
        match.extend({"alternate": alt, **r} for r in ordered(common))
        print(alt, len(tests), flush=True)
    ensure(len(full) == 34, "current scope extent")
    return ordered(full), match


def old(exe, trees, d):
    full, paired = two_releases(d)
    _, tip = d.samples[Z]["nuclear"]
    ensure(tip == 9252, "Zostera tip")
    output = []
    for scope, match in (("full", full), ("runs", paired)):
        second = 10693 if scope == "full" else tip
        tests = [build_request(d, (P, n, Z, q), match, (10693, second)) for n, q in PHYL]
        source = ((key, raw) for _, key, raw in release_rows(K3))
        if scope == "full":
            data, _ = count(exe, tests, zip(source), ("kew3",), 354, -1)
        else:
            ensure(next(source)[0] == "species", "no K3 species control")
            data, common = count(
                exe, tests, zip(source, numerical(trees, PANEL), strict=True), ("kew3", PANEL), 353
            )
        output.extend({"scope": scope, **r} for r in ordered(data))
    output.extend({"scope": "paired", **r} for r in ordered(common))
    return output


def run(trees, out=None):
    d = Design()
    direct, chains, limits = trace(d)
    qs, origins = questions(d, direct)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "reference"
        compile_worker(exe)
        ledger, common = standard(exe, trees, d, qs)
        older = old(exe, trees, d)
    return deliver(
        out or COUNTS,
        {
            "chains": chains,
            "limits": limits,
            "origins": origins,
            "coverage": coverage(d, qs),
            "ledger": ledger,
            "common": common,
            "kew3": older,
            "summary.json": dump(
                {
                    "version": VERSION,
                    "current": len(ledger),
                    "matched": len(common),
                    "kew3": len(older),
                    "sources": len(origins),
                }
            ),
        },
        out is None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    print(run(**vars(p.parse_args())))
