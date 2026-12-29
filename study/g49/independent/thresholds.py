"""Post hoc audit of the two interactions. Exact, per-marker C-share bounds."""

import gzip
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256

from study.g40.constraints.history import check, read, verified
from study.g40.constraints.provenance import CELL

from .merge import direction

# Selected after comparing the two separate tests with the full crossing.
RETAINED = "z24-retained"
CONTRACTED = "z24-contracted"
OLD = "z24-loci"
CONFLICT = "i10-n00474"
PARENT = "i10-n00468"
LOST = "i10-n36204"
FIELDS = ("n", "vote", "n0", "half0", "n1", "half1")
CELL_FIELDS = "x z y d A B C U"


def interested(panel, node, q, record):
    if record == "tbm002004":
        return panel in {OLD, RETAINED} and (
            node == CONFLICT or (node == PARENT and q == "O")
        )
    if node != LOST:
        return False
    if record == "tbm014310":
        return panel == "onekp-loci"
    return record == "tbm005332" and panel in {OLD, CONTRACTED} and q == "I"


def history(study):
    source = {
        r["record"]: (r["sample"], r["tip"])
        for r in read(study / "voucher2/incidence.tsv.gz")
    }
    units = {
        record: (r["unit"], r["block"])
        for r in read(study / "g28/results/units.tsv.gz")
        for record in r["records"].split(",")
    }
    columns = {}
    for version in ("g40", "g41"):
        path = study / version
        verified(path / "counts", "ledger.tsv.gz")
        indexed = {
            (r["panel"], r["node"], r["question"]): (
                int(r["units"]),
                int(r["loci"]),
                r["sha256"],
            )
            for r in read(path / "counts/ledger.tsv.gz")
        }
        previous = {}
        with_columns = defaultdict(int)
        for r in read(path / "scores/profiles.tsv.gz"):
            if r["node"] not in {LOST, CONFLICT, PARENT}:
                continue
            key = r["panel"], r["node"], r["question"]
            j = with_columns[key]
            with_columns[key] += 1
            check(r["unit"] > previous.get(key, ""), "nonsequential identifier")
            previous[key] = r["unit"]
            raw = r["record"]
            if interested(*key, raw):
                sample, tip = source[raw]
                unit, block = units[raw]
                check(
                    raw
                    and unit == r["unit"]
                    and tip == r["tip"]
                    and key not in columns,
                    "individual registration",
                )
                columns[key] = (
                    j,
                    *indexed[key],
                    block,
                    unit,
                    raw,
                    sample,
                    tip,
                    *(r[k] for k in FIELDS),
                )
        for key, width in with_columns.items():
            check(indexed[key][0] == width, "column order")
    check(len(columns) == 10, "counterexample profiles")
    return columns


def unpack(columns, labels, base, alternatives):
    for panel in sorted({key[0] for key in columns}):
        folder = alternatives if panel in {RETAINED, CONTRACTED} else base
        source = panel.split("-")[0] + "-loci"
        meta = json.loads((folder / "manifest.json").read_text(encoding="utf8"))
        check(meta["panels"][panel]["loci"] == labels[source], "marker order")
        with (folder / (panel + ".bin.gz")).open("rb") as tape:
            for r in read(folder / (panel + ".tsv")):
                key = panel, r["node"], r["question"]
                if key not in columns:
                    continue
                j, width, n, expected = columns[key][:4]
                tape.seek(int(r["offset"]))
                block = gzip.decompress(tape.read(int(r["bytes"])))
                check(
                    len(block) == n * width * CELL.size
                    and sha256(block).hexdigest() == expected
                    and n == len(labels[source]),
                    "integer block",
                )
                yield (
                    key,
                    [
                        CELL.unpack_from(block, CELL.size * (i * width + j))
                        for i in range(n)
                    ],
                )


def counts(files, columns, labels, base, alternatives):
    check((base is None) == (alternatives is None), "use both source directories")
    if base is None:
        cached = iter(read(files.directory / "cells.tsv.gz"))
    else:
        external = dict(unpack(columns, labels, base, alternatives))
        check(external.keys() == columns.keys(), "source tape coverage")
    profiles, cells, keyed = [], [], {}
    for i, (key, data) in enumerate(sorted(columns.items())):
        p, _, q = key
        profiles.append((i, *key, *data))
        array = {}
        for j, name in enumerate(labels[p.split("-")[0] + "-loci"]):
            if base is None:
                r = next(cached)
                check(
                    (int(r["profile"]), int(r["position"]), r["locus"]) == (i, j, name),
                    "incorrect cached cell",
                )
                a = tuple(int(r[c]) for c in CELL_FIELDS.split())
            else:
                a = external[key][j]
            x, z, y, d, *v = a
            check(
                min(a) >= 0 and x * z * y * d == sum(v) and (x if q == "O" else y) <= 1,
                "denominator",
            )
            if sum(v):
                array[j] = tuple(Fraction(c, sum(v)) for c in v[:3])
            cells.append((i, j, name, *a))
        keyed[key] = i, array
    if base is None:
        check(next(cached, None) is None, "trailing cells")
    files.table(
        "profiles.tsv",
        "profile panel node question column width loci sha256 block unit "
        "record sample tip n vote n0 half0 n1 half1",
        profiles,
    )
    files.table("cells.tsv.gz", "profile position locus " + CELL_FIELDS, cells)
    return keyed


def lower(values):
    """Smallest equal-locus share after one further deletion. Ties count."""
    check(len(values) >= 2, "cannot take a second deletion")
    return (sum(values) - max(values)) / (len(values) - 1)


def grade(observed, removed):
    output, bounds = [], []
    for parity in (None, 0, 1):
        values = [
            x
            for i, x in observed.items()
            if i != removed and (parity is None or i % 2 == parity)
        ]
        n = len(values)
        if n < 2:
            vote = "single" if n else "missing"
            bounds.append("")
        else:
            a, b, c = [lower(v) for v in zip(*values)]
            bounds.append(c)
            vote = next(
                (x for x, share in zip("ABC", (a, b, c)) if 2 * share > 1),
                "mixed",
            )
        output.extend((str(n), vote))
    return tuple(output), tuple(bounds)


def inspect(study, files, labels, failures, losses, base, alternatives):
    columns = history(study)
    keyed = counts(files, columns, labels, base, alternatives)
    check(
        all(x[:3] == (RETAINED, "strict", OLD) and x[3] % 2 == 0 for x in failures)
        and all(x[:3] == (CONTRACTED, "strict", OLD) and x[3] % 2 == 0 for x in losses),
        "unexpected intervention",
    )
    hard = {x[3] for x in failures}
    lost = {x[3] for x in losses}
    check(len(hard) * 2 == len(failures) and len(lost) == len(losses), "cases")
    decompose(files, keyed, labels[OLD], hard, lost)
    output = []
    for key, (i, fractions) in sorted(keyed.items()):
        p, k, q = key
        measured = labels[p.split("-")[0] + "-loci"]
        triggered = set()
        for j in range(-1, len(measured)):
            words, bounds = grade(fractions, j)
            if j < 0:
                check(words == columns[key][-6:], "original vote")
            passed = direction(q, *words[1::2]) in {5, 10}
            if passed:
                triggered.add(j)
            output.append(
                (
                    i,
                    j,
                    measured[j] if j >= 0 else "",
                    int(j in fractions),
                    *words,
                    *bounds,
                    int(passed),
                )
            )
        all_positions = set(range(-1, len(measured)))
        if p == "onekp-loci":
            check(not fractions and not triggered, "absent supporting material")
        elif k == LOST:
            check(
                triggered == all_positions - (lost if p == CONTRACTED else set()),
                "loss",
            )
        elif q == "O":
            check(triggered == all_positions, "opposing exclusion changed")
        else:
            check(triggered == (hard if p == RETAINED else set()), "clash")
    files.table(
        "thresholds.tsv.gz",
        "profile position locus measured n vote n0 half0 n1 half1 "
        "minC minC0 minC1 split_trigger",
        output,
    )


def margin(share, genes):
    """Odd, missing and no deletion all leave the even half unchanged."""
    original = lower(tuple(share.values()))
    values = {}
    for i in range(len(genes)):
        values[i] = (
            lower([v for j, v in share.items() if j != i]) if i in share else original
        )
    return original, values


def decompose(files, keyed, genes, hard, lost):
    contrasts, subsets = [], []
    for p, k, witnessed in ((RETAINED, CONFLICT, hard), (CONTRACTED, LOST, lost)):
        left, right = [
            {i: v[2] for i, v in keyed[name, k, "I"][1].items() if not i % 2}
            for name in (OLD, p)
        ]
        changed = sorted(
            i for i in left.keys() | right.keys() if left.get(i) != right.get(i)
        )
        check(len(changed) == 2, "even C-share count")
        for bit, i in enumerate(changed):
            contrasts.append(
                (p, k, bit, i, genes[i], left.get(i, ""), right.get(i, ""))
            )
        original, old = margin(left, genes)
        for mask in range(1 << len(changed)):
            share = left.copy()
            altered = []
            for bit, i in enumerate(changed):
                if (mask >> bit) & 1:
                    altered.append(genes[i])
                    if i in right:
                        share[i] = right[i]
                    else:
                        del share[i]
            start, after = margin(share, genes)
            moved = {i for i, x in after.items() if (2 * x > 1) != (2 * old[i] > 1)}
            matched = moved == witnessed
            if mask == 3:
                check(matched, "both changes should restore the graph witnesses")
            check(
                all((2 * old[i] > 1) == (2 * original > 1) for i in after)
                and (2 * start > 1) == (2 * original > 1),
                "unexpected baseline shift",
            )
            subsets.append(
                (
                    p,
                    k,
                    mask,
                    ",".join(altered),
                    len(share),
                    start,
                    min(after.values()),
                    max(after.values()),
                    sum(2 * v == 1 for v in after.values()),
                    len(moved),
                    int(matched),
                    ",".join(genes[i] for i in sorted(moved)),
                )
            )
    files.table(
        "changes_C.tsv", "treatment node bit position locus original revised", contrasts
    )
    files.table(
        "margins.tsv",
        "treatment node mask altered n0 pre_minC0 minimum maximum ties flips matched loci",
        subsets,
    )
