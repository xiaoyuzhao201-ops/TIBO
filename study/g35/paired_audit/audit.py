"""Independent G35 quartet histograms and nested equal-weight sensitivity."""

import argparse
import csv
import gzip
import io
import json
import math
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

GPWG = ("main", "strict", "reduced")
PANELS = GPWG + ("k4", "k3")
MODES = {"matched": ("main", "k4", "k3"), "trio": GPWG, "shared": PANELS}
PARTS = {"4527", "5434", "5945", "5950"}
SYMBOLS = "ABCU"
G33 = "study/g33/inputs"
G35 = "study/g35"


def check(ok, why):
    if not ok:
        raise ValueError(why)


def records(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def digest(value):
    return sha256(value.encode("ascii")).hexdigest()


@contextmanager
def table(path, columns):
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz,
        io.TextIOWrapper(gz, encoding="ascii", newline="") as stream,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        yield writer.writerow


def members(text):
    return {int(i) for i in text.split(",") if i}


def tests(root, grass):
    pairs = list(records(root / "study/kew3_pair/pairs.tsv.gz"))
    universe = {int(r["left"]) for r in pairs}
    check(len(pairs) == len(universe) == 7239 and grass <= universe, "wrong sample registration")
    layout = {}
    for spec, r in zip(
        records(root / G33 / "tests.tsv.gz"), records(root / G33 / "matrix.tsv.gz"), strict=True
    ):
        t = r["test"]
        x, z, y, d = (members(r[k]) for k in "xzyd")
        check(r["mode"] in ("include", "exclude"), "outside selector")
        if r["mode"] == "exclude":
            d = universe - (x | z | y | d)
        group = x, z, y, d
        signature = digest("|".join(",".join(map(str, sorted(g))) for g in group))
        check(
            spec["test"] == t == "g33-" + signature[:20]
            and spec["sha256"] == signature
            and (x | z | y | d) <= universe
            and sum(map(len, group)) == len(x | z | y | d),
            "G33 question mismatch",
        )
        visible = tuple(sorted(g & grass) for g in group)
        if all(visible):
            check(t not in layout, "duplicate question")
            layout[t] = visible
    check(len(layout) == 64, "changed projected scope")
    return layout


def prepare(root, stream):
    trees = {p: {} for p in PANELS}
    registration = defaultdict(dict)
    for source, register in (
        ("inputs/trees", "inputs/inventory"),
        ("matched/reference", "matched/ledger"),
    ):
        for r, s in zip(
            records(root / G35 / (source + ".tsv.gz")),
            records(root / G35 / (register + ".tsv.gz")),
            strict=True,
        ):
            p, g, text = r["panel"], r["gene"], r["tree"]
            ids = list(map(int, re.findall("[0-9]+", text)))
            leaves = set(ids)
            check((p, g) == (s["panel"], s["gene"]) and g not in trees[p], "tree inventory key")
            check(len(leaves) == len(ids) == int(s.get("used", s.get("leaves"))), "tree leaf count")
            if p in GPWG:
                check(
                    not leaves & members(s["repeated"]) and digest(text) == s["projected_sha256"],
                    "GPWG projection or exclusion",
                )
            registration[p][g] = leaves
            trees[p][g] = text
    grass = registration["main"]["species"]
    layout = tests(root, grass)
    check(len(grass) == 429, "main species tree")
    for p in GPWG:
        trees[p].pop("species")
        check(all(leaves <= grass for leaves in registration[p].values()), "new leaf beyond projection")
        check(
            {g for g in trees[p] if not g.isdecimal()}
            == {g + "_" + part for g in PARTS for part in ("1P", "2P")},
            "unexpected split tree",
        )
    ordinal = {g: i for i, g in enumerate(trees["k4"])}
    check(len(ordinal) == 353 and list(ordinal) == list(trees["k3"]), "Kew marker order")
    jobs = tuple(trees["main"])
    check(
        all(g.split("_")[0] in ordinal for g in jobs)
        and trees["reduced"].keys() == trees["main"].keys()
        and trees["strict"].keys() < trees["main"].keys(),
        "missing primary markers",
    )
    print(len(grass), len(layout), len(jobs), file=stream)
    print(*sorted(grass), file=stream)
    for groups in layout.values():
        for group in groups:
            print(len(group), *group, file=stream)
    for gene in jobs:
        print(gene, *(trees[p].get(gene, "-") for p in PANELS), file=stream)
    stream.seek(0)
    return layout, ordinal, registration


def decode(value):
    out = {}
    for cell in value.split(",") if value else ():
        key, n = cell.split(":")
        check(key not in out and n.isdecimal() and int(n) > 0, "malformed sparse cell")
        out[key] = int(n)
    return out


def marginals(mode, test, histogram, seen):
    """A shared cell can only lose quartets relative to its parent scope."""
    parents = {"matched": ("main",), "trio": GPWG, "shared": ("matched", "trio")}
    for parent in parents.get(mode, ()):
        slots = [MODES[mode].index(p) for p in MODES.get(parent, (parent,))]
        projected = Counter()
        for pattern, count in histogram.items():
            projected["".join(pattern[j] for j in slots)] += count
        check(projected <= seen[parent, test], "impossible shared-direction marginal")
    seen[mode, test] = Counter(histogram)


def enumerate_all(args, stream, layout, registration):
    keys = tuple(layout)
    by_test = defaultdict(dict)
    turns = defaultdict(Counter)
    slots = Counter()
    measured = Counter()
    expected = {}
    for r in records(args.root / G35 / "counts/paired.tsv.gz"):
        key = r["mode"], r["gene"], r["test"]
        check(key not in expected, "duplicate paired question")
        expected[key] = (tuple(int(r[k]) for k in "xzyd"), r["cells"])
    fields = ["mode", "gene", "test", "x", "z", "y", "d", "cells"]
    with (
        table(args.out / "paired.tsv.gz", fields) as joint,
        table(args.out / "native.tsv.gz", fields) as native,
        subprocess.Popen(
            [args.counter.resolve()], stdin=stream, stdout=subprocess.PIPE, text=True, encoding="ascii"
        ) as proc,
    ):
        try:
            previous = None
            for row in proc.stdout:
                mode, gene, j, x, z, y, d, text = row.rstrip("\n").split("\t")
                if gene != previous:
                    previous, visible, seen = gene, {}, {}
                test = keys[int(j)]
                sizes = tuple(map(int, (x, z, y, d)))
                face = MODES.get(mode, (mode,))
                if (mode, gene) not in visible:
                    visible[mode, gene] = set.intersection(*(registration[p][gene] for p in face))
                common = visible[mode, gene]
                check(
                    sizes == tuple(len(common.intersection(group)) for group in layout[test]),
                    "mismatched available leaves",
                )
                counts = decode(text)
                check(
                    sum(counts.values()) == math.prod(sizes)
                    and all(len(key) == len(face) and set(key) <= set(SYMBOLS) for key in counts),
                    "invalid joint cells",
                )
                marginals(mode, test, counts, seen)
                slots[mode] += 1
                measured[mode] += bool(counts)
                turns[mode].update(counts)
                result = (mode, gene, test, *sizes, text)
                if mode in MODES:
                    dims, prior = expected.pop((mode, gene, test))
                    check(
                        dims == sizes and decode(prior) == counts,
                        f"paired mismatch {mode} {gene} {test}",
                    )
                    joint(result)
                else:
                    native(result)
                    panel = by_test[mode, test]
                    check(gene not in panel, "repeated native question")
                    panel[gene] = tuple(counts.get(k, 0) for k in SYMBOLS)
            check(proc.wait() == 0 and not expected, "missing joint rows")
        finally:
            if proc.poll() is None:
                proc.kill()
    check(
        slots
        == {p: 64 * n for p, n in zip((*GPWG, *MODES), (331, 315, 331, 323, 307, 307), strict=True)},
        "incorrect mode coverage",
    )
    summary = {}
    with table(args.out / "turns.tsv.gz", ["mode", "pattern", "count"]) as put:
        for mode, n in slots.items():
            for label, total in sorted(turns[mode].items()):
                put((mode, label, total))
            summary[mode] = {
                "tests_by_tree": n,
                "measured": measured[mode],
                "quartets": sum(turns[mode].values()),
                "patterns": len(turns[mode]),
            }
    return by_test, summary


def mean(values):
    """Average distributions, not raw counts; every row is normalized first."""
    return tuple(sum(v) / len(values) for v in zip(*values, strict=True))


def assess(rows):
    n = len(rows)
    if not n:
        return ("missing", *[""] * 7)
    shares = mean(rows)
    check(sum(shares) == 1, "nonunit normalized votes")
    if n == 1:
        return ("single", *shares, "", "", "")
    lower = tuple((shares[i] * n - max(row[i] for row in rows)) / (n - 1) for i in range(3))
    result = next((k for k, v in zip(("xz", "xy", "yz"), lower, strict=True) if 2 * v > 1), "mixed")
    return result, *shares, *lower


def sensitivity(out, native, ordinal):
    stats = {}
    fields = [
        "panel",
        "test",
        "treatment",
        "usable",
        "vote",
        "share_xz",
        "share_xy",
        "share_yz",
        "share_u",
        "min_xz",
        "min_xy",
        "min_yz",
        "n0",
        "half0",
        "n1",
        "half1",
    ]
    part = [
        "panel",
        "test",
        "gene",
        "first",
        "second",
        "n_parts",
        "share_xz",
        "share_xy",
        "share_yz",
        "share_u",
    ]
    with table(out / "sensitivity.tsv.gz", fields) as put, table(out / "parts.tsv.gz", part) as split:
        for p in GPWG:
            complete = Counter()
            additions = Counter()
            changes = []
            halves = []
            for (panel, t), trees in native.items():
                if panel != p:
                    continue
                single = {}
                pieces = {g: {} for g in PARTS}
                for gene, counts in trees.items():
                    total = sum(counts)
                    if total:
                        value = tuple(Fraction(i, total) for i in counts)
                        if gene.isdecimal():
                            single[gene] = value
                        else:
                            key, suffix = gene.split("_")
                            pieces[key][suffix] = value
                extra = {}
                for gene in sorted(pieces, key=ordinal.get):
                    rows = pieces[gene]
                    if rows:
                        extra[gene] = mean(list(rows.values()))
                    additions[len(rows)] += 1
                    split(
                        (
                            p,
                            t,
                            gene,
                            int("1P" in rows),
                            int("2P" in rows),
                            len(rows),
                            *extra.get(gene, [""] * 4),
                        )
                    )
                check(not single.keys() & pieces.keys(), "single marker also split")
                votes = []
                for label, selected in (("single_tree", single), ("with_parts", single | extra)):
                    full = assess(list(selected.values()))
                    sections = []
                    for k in (0, 1):
                        sub = [v for g, v in selected.items() if ordinal[g] % 2 == k]
                        sections.extend([len(sub), assess(sub)[0]])
                    put((p, t, label, len(selected), *full, *sections))
                    complete[label, len(selected) > 0] += 1
                    votes.append((full[0], sections[1], sections[3]))
                if votes[0][0] != votes[1][0]:
                    changes.append([t, votes[0][0], votes[1][0]])
                if votes[0][1:] != votes[1][1:]:
                    halves.append([t, *votes])
            check(
                sum(additions.values()) == 256 and sum(complete.values()) == 128, "sensitivity coverage"
            )
            stats[p] = {
                "eligible_parts": {i: additions[i] for i in range(3)},
                "overall_changes": changes,
                "half_changes": halves,
            }
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--counter", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    check(
        args.out.resolve() != (args.root / G35 / "counts").resolve(), "use a separate audit directory"
    )
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryFile("w+", dir=args.out) as stream:
        layout, ordinal, registration = prepare(args.root, stream)
        native, summary = enumerate_all(args, stream, layout, registration)
    result = {"joint_and_native": summary, "sensitivity": sensitivity(args.out, native, ordinal)}
    (args.out / "summary.json").write_text(
        json.dumps(result, sort_keys=True, indent=2) + "\n", encoding="ascii"
    )
    print("All paired counts agree. See summary.json for visibility and split-marker changes.")


if __name__ == "__main__":
    main()
