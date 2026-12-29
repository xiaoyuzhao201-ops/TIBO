"""Recheck the original and newly conflicting Z24 requirements on the same loci."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from study.g40.constraints.history import check, read, verified
from study.g40.constraints.provenance import CELL, decide
from study.g40.constraints.storage import Tables, destination

HERE = Path(__file__).resolve().parent
BEFORE = "z24-loci"
AFTER = "z24-retained"
NUMERIC = [
    "x",
    "z",
    "y",
    "d",
    "old_A",
    "old_B",
    "old_C",
    "old_U",
    "new_A",
    "new_B",
    "new_C",
    "new_U",
]


def demands(folder):
    cases = list(read(folder / "deferrals.tsv"))
    affected = Counter()
    triggers = Counter()
    for row in cases:
        check(
            (row["layer"], row["weaker"], row["stronger"]) == ("working", "g40", AFTER),
            "additional comparison needs separate audit",
        )
        a = row["node"], row["block"], row["action"]
        b = row["new_node"], row["new_block"], row["new_action"]
        affected[a] += 1
        triggers[b] += 1
    check(not set(affected) & set(triggers), "both trigger and suspended")
    for panel in ("g40", AFTER):
        pairs = set()
        for r in read(folder / panel / "conflicts.tsv.gz"):
            if (r["layer"], r["policy"]) != ("working", "split"):
                continue
            pair = frozenset(
                (r[p + "node"], r[p + "block"], r[p + "action"]) for p in ("", "other_")
            )
            pairs.add(pair)
        if panel == "g40":
            check(
                set(affected).isdisjoint(set().union(*pairs)),
                "old demands were already suspended",
            )
        else:
            for row in cases:
                x = frozenset(
                    (row[p + "node"], row[p + "block"], row[p + "action"])
                    for p in ("", "new_")
                )
                check(x in pairs, ("missing conflict", x))
    return affected, triggers


def profiles(study, affected, triggers):
    block_rows = list(read(study / "g28/results/units.tsv.gz"))
    blocks = {r["unit"]: r["block"] for r in block_rows}
    membership = {r["unit"]: set(r["records"].split(",")) for r in block_rows}
    incidence = {r["record"]: r for r in read(study / "voucher2/incidence.tsv.gz")}
    nodes = {k for k, b, a in affected.keys() | triggers.keys()}
    collected = {}
    fields = ["n", "vote", "n0", "half0", "n1", "half1"]
    for version, panel in [("g40", BEFORE), ("g41", AFTER)]:
        folder = study / version
        verified(folder / "scores", "profiles.tsv.gz")
        verified(folder / "counts", "ledger.tsv.gz")
        ledger = {
            (r["node"], r["question"]): r
            for r in read(folder / "counts/ledger.tsv.gz")
            if r["panel"] == panel and r["node"] in nodes
        }
        widths = Counter()
        by_key = {}
        for r in read(folder / "scores/profiles.tsv.gz"):
            k = r["node"]
            q = r["question"]
            x = r["unit"]
            if k not in nodes or (version == "g41" and r["panel"] != panel):
                continue
            j = widths[k, q, r["panel"]]
            widths[k, q, r["panel"]] += 1
            request = k, blocks[x], "in" if q == "I" else "out"
            if request not in affected and request not in triggers:
                continue
            check(r["panel"] == panel, ("other panel also represents this block", r))
            ref = ledger[k, q]
            raw = r["record"]
            check(
                raw in membership[x]
                and incidence[raw]["tip"] == r["tip"]
                and incidence[raw]["study"] == "nuclear",
                "sample mismatch",
            )
            h = (request, x, raw, r["tip"], j, int(ref["units"]))
            check(h not in by_key, "duplicate material")
            by_key[h] = (tuple(r[f] for f in fields), ref["sha256"])
        check(
            all(widths[k, q, panel] == int(r["units"]) for (k, q), r in ledger.items()),
            "matrix width",
        )
        collected[panel] = by_key
    check(collected[BEFORE].keys() == collected[AFTER].keys(), "unaligned profiles")
    check(
        {x[0] for x in collected[BEFORE]} == affected.keys() | triggers.keys(),
        "missing requirements",
    )
    return collected


def load(path, panel, markers, selected):
    meta = json.loads((path / "manifest.json").read_bytes())
    check(meta["panels"][panel]["loci"] == markers, "marker sequence")
    columns = defaultdict(dict)
    for entry, (_, digest) in selected.items():
        ((k, _, act), _, _, _, j, width) = entry
        columns[k, "I" if act == "in" else "O"][j] = entry, width, digest
    out = {}
    with (path / f"{panel}.bin.gz").open("rb") as f:
        for r in read(path / f"{panel}.tsv"):
            key = r["node"], r["question"]
            if key not in columns:
                continue
            f.seek(int(r["offset"]))
            data = gzip.decompress(f.read(int(r["bytes"])))
            found = sha256(data).hexdigest()
            for j, (entry, width, digest) in columns.pop(key).items():
                check(
                    found == digest and len(data) == width * len(markers) * CELL.size,
                    ("block integrity", key),
                )
                out[entry] = [
                    CELL.unpack_from(data, CELL.size * (width * i + j))
                    for i in range(len(markers))
                ]
    check(not columns, "missing blocks")
    return out


def paired(study, inputs, markers, old_tape, new_tape):
    if old_tape is None:
        rows = iter(read(study / "g41/constraints/triggers/counts.tsv.gz"))
    else:
        before = load(old_tape, BEFORE, markers, inputs[BEFORE])
        after = load(new_tape, AFTER, markers, inputs[AFTER])
    for ordinal, key in enumerate(sorted(inputs[BEFORE]), 1):
        result = []
        for j, gene in enumerate(markers):
            if old_tape is None:
                row = next(rows)
                check(
                    (int(row["profile"]), int(row["position"]), row["locus"])
                    == (ordinal, j, gene),
                    "misaligned counts",
                )
                counts = tuple(int(row[k]) for k in NUMERIC)
            else:
                a, b = before[key][j], after[key][j]
                check(a[:4] == b[:4], ("changed side size", ordinal, j))
                counts = (*a, *b[4:])
            x, z, y, d, *votes = counts
            check(
                x * z * y * d == sum(votes[:4]) == sum(votes[4:]) and min(counts) >= 0,
                ("denominator", ordinal, j),
            )
            check(
                all(votes[i + 4] >= votes[i] for i in range(3)),
                ("resolved direction lost", ordinal, j),
            )
            result.append(counts)
        yield ordinal, key, result
    if old_tape is None:
        check(next(rows, None) is None, "extra counts")


def score(data, start):
    result = []
    for half in (None, 0, 1):
        votes = [
            r[start : start + 4]
            for j, r in enumerate(data)
            if (half is None or j % 2 == half) and sum(r[start : start + 4])
        ]
        result.extend((str(len(votes)), decide(votes)))
    return tuple(result)


def run(study, output, old_tape, new_tape):
    check((old_tape is None) == (new_tape is None), "provide both count tapes")
    check(
        output is None or old_tape is not None,
        "archiving requires the original count tapes",
    )
    destination(output)
    files = Tables(HERE / "triggers", output)
    affected, triggers = demands(study / "g41/constraints/results")
    inputs = profiles(study, affected, triggers)
    markers = [
        r["locus"]
        for r in read(study / "g40/counts/markers.tsv.gz")
        if r["panel"] == BEFORE
    ]
    cmp = [
        r
        for r in read(study / "g41/splits/comparisons.tsv")
        if r["before"] == AFTER and r["after"] == BEFORE
    ]
    check(
        [r["locus"] for r in cmp] == markers
        and all(
            r["same_leaves"] == "1" and r["gained"] == "0" and r["status"] == "matches"
            for r in cmp
        ),
        "unverified split refinement",
    )
    counts = []
    index = []
    changes = []
    fired = defaultdict(set)
    for ordinal, key, data in paired(study, inputs, markers, old_tape, new_tape):
        request, x, raw, tip, column, width = key
        before, after = score(data, 4), score(data, 8)
        check(
            before == inputs[BEFORE][key][0] and after == inputs[AFTER][key][0],
            ("profile vote", ordinal),
        )
        old = before[1] == before[3] == before[5] and before[1] in ("B", "C")
        new = after[1] == after[3] == after[5] and after[1] in ("B", "C")
        check(not old or new, "strong direction lost")
        if old:
            fired[BEFORE].add(request)
        if new:
            fired[AFTER].add(request)
        index.append(
            (
                ordinal,
                "trigger" if request in triggers else "suspended",
                *request,
                x,
                raw,
                tip,
                column,
                width,
                *before,
                after[1],
                after[3],
                after[5],
                int(old),
                int(new),
                inputs[BEFORE][key][1],
                inputs[AFTER][key][1],
            )
        )
        counts.extend((ordinal, j, markers[j], *row) for j, row in enumerate(data))
        if request in triggers and new:
            for half in (0, 1):
                direction = "ABC".index(after[1])
                measured = [
                    r for i, r in enumerate(data) if i % 2 == half and sum(r[4:8])
                ]

                def floor(start, direction=direction, measured=measured):
                    shares = [
                        Fraction(r[start + direction], sum(r[start : start + 4]))
                        for r in measured
                    ]
                    return (sum(shares) - max(shares)) / (len(shares) - 1)

                a, b = floor(4), floor(8)
                check(
                    (a > Fraction(1, 2)) == (before[3 + half * 2] == after[1])
                    and b > Fraction(1, 2),
                    "threshold",
                )
                changes.append(
                    (
                        ordinal,
                        half,
                        triggers[request],
                        len(measured),
                        after[1],
                        sum(r[8 + direction] > r[4 + direction] for r in measured),
                        sum(r[8 + direction] - r[4 + direction] for r in measured),
                        str(a),
                        str(b),
                        int(a <= Fraction(1, 2) < b),
                    )
                )
    check(
        fired[BEFORE] == affected.keys()
        and fired[AFTER] == affected.keys() | triggers.keys(),
        "wrong before/after state",
    )
    files.table(
        "profiles.tsv",
        "profile role node block action unit record tip column width n vote n0 half0 n1 half1 new_vote new_half0 new_half1 old_fired new_fired before_sha256 after_sha256",
        index,
    )
    files.table("counts.tsv.gz", "profile position locus " + " ".join(NUMERIC), counts)
    files.table(
        "thresholds.tsv",
        "profile half displaced n direction gained_loci gained_quartets old_floor new_floor crossed",
        changes,
    )
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--cells", type=Path)
    p.add_argument("--alternates", type=Path)
    args = p.parse_args()
    run(args.study, args.out, args.cells, args.alternates)
