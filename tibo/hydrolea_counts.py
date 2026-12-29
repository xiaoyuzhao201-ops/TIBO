"""G38 joint integer tables. Neither endpoint can be imputed when its terminal is absent."""

import argparse
import json
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmark import deliver
from .challenge import read_transcript
from .early_counts import G33, GENES, SIGNALS, WORDS, encoded
from .early_profiles import CELL, within
from .hydrolea_input import (
    CELLS,
    HOME,
    MODELS,
    PANELS,
    POLICIES,
    VERSION,
    X_PARTS,
    Design,
    K,
    compute,
)
from .systematics import check_file, dump, ensure, rows

MAIN = "34+" + MODELS[2]
ENDPOINTS = ("18512", "18513")
BOTH = ("34", MAIN)
DIRECT = HOME / "independent/joint.tsv.gz"
DIM = ("x", "z1", "z2", "y", "d")
FIELDS = (*DIM, *[label + "_" + s for label in ("a", "b") for s in SIGNALS])
PAIR_FIELDS = tuple(a + "_" + b for a, b in product(SIGNALS, repeat=2))
STATES = tuple(x + y for x, y in product(WORDS, repeat=2))


def verify_record(cell):
    ensure(len(cell) == 29 and min(cell) >= 0, "invalid switch table")
    x, a, b, y, d = cell[:5]
    n = x * y * d
    joint = cell[13:]
    ensure(
        a <= 1
        and b <= 1
        and sum(cell[5:9]) == a * n
        and sum(cell[9:13]) == b * n
        and sum(joint) == n * a * b,
        "impossible switch denominator",
    )
    if a and b:
        ensure(
            tuple(sum(joint[i : i + 4]) for i in range(0, 16, 4)) == cell[5:9]
            and tuple(sum(joint[i::4]) for i in range(4)) == cell[9:13],
            "impossible paired margin",
        )


def decode(row):
    v = [int(row[k]) for k in FIELDS]
    sparse = {}
    for piece in row["joint"].split(",") if row["joint"] else ():
        word, value = piece.split(":")
        ensure(word in STATES and word not in sparse and int(value) > 0, "bad switch encoding")
        sparse[word] = int(value)
    c = tuple(v + [sparse.get(w, 0) for w in STATES])
    verify_record(c)
    return c


def totals(cell):
    x, a, b, y, d = cell[:5]
    return x, a + b, y, d, *(i + j for i, j in zip(cell[5:9], cell[9:13]))


def independent(file):
    expected = {}
    for r in rows(file):
        band = {"34": "34", "34z": MAIN}[r["panel"]]
        name = MODELS[2] if r["version"] == "z24" else r["version"]
        key = r["gene"], band, name, r["test"]
        ensure(key not in expected, "repeated leaf-switch audit")
        expected[key] = tuple(int(r[k]) for k in (*DIM, "n", *PAIR_FIELDS))
    ensure(len(expected) == 10590, "missing companion rows")
    return expected


def historical(tapes, design):
    if tapes is None:
        return {}
    path = G33 / "counts/index.json"
    info = json.loads(path.read_bytes())
    ensure(
        info["loci"] == GENES and check_file(tapes / "trials.json") == info["trial_sha256"],
        "wrong G33 tapes",
    )
    prior = {}
    for panel in info["trials"]:
        buf = read_transcript(tapes, panel)
        mode = panel["side"]
        versions = {"left": ("4.0",), "right": ("3.0",), "pair": ("4.0", "3.0")}[mode]
        for k in design.tests:
            j = info["tests"].index(k)
            for i, g in enumerate(GENES):
                for pos, v in enumerate(versions):
                    offset = ((i * len(info["tests"]) + j) * len(versions) + pos) * CELL.size
                    prior[g, "34" if mode == "pair" else v, v, k] = CELL.unpack_from(buf, offset)
    return prior


def partition(whole, large, small):
    ensure(
        whole[1:5] == large[1:5] == small[1:5]
        and whole[0] == large[0] + small[0]
        and all(c == a + b for a, b, c in zip(large[5:], small[5:], whole[5:], strict=True)),
        "non-additive partition of the X arm",
    )


def nested(group, design):
    for q in design.tests:
        for v in K:
            ensure(within(group["34", v, q], group[v, v, q]), "Kew intersection not nested")
        for v in MODELS[2:]:
            scope = "34+" + v
            for k in K:
                ensure(
                    within(group[scope, k, q], group["34", k, q]), "intersection exceeds Kew pair"
                )
            ensure(within(group[scope, v, q], group[v, v, q]), "intersection exceeds Z24")
        for scope in BOTH:
            for v in design.scopes[scope][0]:
                partition(
                    group[scope, v, q], *(group[scope + "." + part, v, q] for part in X_PARTS[1:])
                )
        for label, (models, part) in design.scopes.items():
            ensure(
                len({group[label, v, q][:5] for v in models}) == 1, "inconsistent shared coverage"
            )
        # The two nominal policies can be compared cell for cell only if their maps coincide.
        for panel in PANELS:
            a, b = [panel + "." + policy for policy in POLICIES]
            if design.coding[a] != design.coding[b]:
                continue
            ensure(group[a, a, q] == group[b, b, q], "matched native Z24 differs")
            for left, right in zip((*K, a), (*K, b), strict=True):
                ensure(
                    group["34+" + a, left, q] == group["34+" + b, right, q],
                    "different counts on identical registration",
                )


def read_raw(raw, design, file=DIRECT, tapes=None):
    independent_rows = independent(file)
    prior = historical(tapes, design)
    data = []
    by_panel = {}
    with raw.open("rb") as f:
        for gene in GENES:
            group = {}
            for band, ver, test in design.markers():
                cell = tuple(map(int, f.readline().split()))
                verify_record(cell)
                group[band, ver, test] = cell
                key = (gene, band, ver, test)
                if band in BOTH:
                    ref = independent_rows.pop(key)
                    ensure(
                        (*cell[:5], sum(cell[13:]), *cell[13:]) == ref, "independent colours differ"
                    )
                if tapes is not None and band in (*K, "34"):
                    ensure(totals(cell) == prior.pop(key), "different G33 cell")
                joint = encoded({w: t for w, t in zip(STATES, cell[13:], strict=True) if t})
                data.append(
                    dict(
                        gene=gene,
                        scope=band,
                        version=ver,
                        test=test,
                        **dict(zip(FIELDS, cell[:13])),
                        joint=joint,
                    )
                )
                bucket = by_panel.setdefault(band, {"rows": 0, "paired": 0, "triples": 0})
                bucket["rows"] += 1
                bucket["paired"] += int(bool(joint))
                bucket["triples"] += sum(cell[13:])
            nested(group, design)
        ensure(
            not f.read(1) and not independent_rows and not prior,
            "incomplete comparison to original panels",
        )
    return data, by_panel


def run(raw, folder=CELLS, verify=True, tapes=None):
    d = Design()
    tables, stats = read_raw(raw, d, DIRECT, tapes)
    notes = {
        "version": VERSION,
        "scopes": d.scopes,
        "tests": d.tests,
        "genes": GENES,
        "rows": len(tables),
        "counts": stats,
        "registration": {label: len(pairs) for label, pairs in d.coding.items()},
        "equal_registration": d.coding[MODELS[2]] == d.coding[MODELS[3]],
    }
    return deliver(folder, dict(switches=tables, **{"summary.json": dump(notes)}), verify)


def replay(trees, folder=CELLS, verify=True, tapes=None):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "counts"
        compute(Design(), trees, path)
        return run(path, folder, verify, tapes)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("trees", type=Path)
    p.add_argument("--g33", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    print(replay(args.trees, args.out or CELLS, args.out is None, args.g33))
