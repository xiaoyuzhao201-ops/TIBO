"""GPWG III G35 independent material deletion audit, Python 3.11+ and C++17."""

import argparse
import csv
import gzip
import io
import json
import math
import re
import struct
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack, contextmanager
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

SOURCES = (("native", "main"), ("common", "main"), ("common", "k4"), ("common", "k3"))
WINDOWS = ("base", "a", "b")
DIRECTIONS = ("xz", "xy", "yz", "unresolved")
BLOCK = struct.Struct("<4I")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    method = gzip.open if path.suffix == ".gz" else open
    with method(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


@contextmanager
def compressed(path):
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=3, mtime=0) as f,
    ):
        yield f


@contextmanager
def table(path, fields):
    with compressed(path) as f, io.TextIOWrapper(f, encoding="ascii", newline="") as txt:
        writer = csv.writer(txt, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        yield writer.writerow


def number_list(values):
    return ",".join(map(str, sorted(values)))


def digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def index(rows, key):
    out = {}
    for row in rows:
        check(row[key] not in out, "repeated " + key)
        out[row[key]] = row
    return out


def questions(root, universe, grass):
    cases = list(read(root / "study/g33/inputs/cases.tsv.gz"))
    spec = index(read(root / "study/g33/inputs/tests.tsv.gz"), "test")
    check(len(spec) == 2837 and len({(r["node"], r["b_sha256"]) for r in cases}) == 1064, "G33 keys")
    selected = {}
    for r in read(root / "study/g33/inputs/matrix.tsv.gz"):
        test = r["test"]
        expected = spec.pop(test)
        x, z, y, d = ({int(i) for i in r[k].split(",") if i} for k in "xzyd")
        check(r["mode"] in ("include", "exclude"), "matrix mode")
        if r["mode"] == "exclude":
            d = universe - (x | z | y | d)
        groups = (x, z, y, d)
        check(
            sum(map(len, groups)) == len(x | z | y | d) and (x | z | y | d) <= universe,
            "not a disjoint selection of G33 records",
        )
        sign = digest("|".join(map(number_list, groups)))
        check(
            sign == expected["sha256"]
            and test == "g33-" + sign[:20]
            and list(map(len, groups)) == [int(expected[k]) for k in "xzyd"],
            "wrong question",
        )
        if all(g & grass for g in groups):
            selected[test] = groups
    check(not spec and len(cases) == 1064, "missing question")
    check(set(selected) <= {r[p] for r in cases for p in (*WINDOWS, "common")}, "no context")
    for r in cases:
        if r["base"] not in selected:
            check(not any(r[p] in selected for p in ("a", "b", "common")), "invalid D subset")
            continue
        x, z, y, d = selected[r["base"]]
        check(
            digest(number_list(x | z)) == r["a_sha256"] and digest(number_list(x | y)) == r["b_sha256"],
            "incorrect source groups",
        )
        for p in ("a", "b", "common"):
            if r[p] in selected:
                a, b, c, other = selected[r[p]]
                check((a, b, c) == (x, z, y) and other <= d, "changed zones")
    projected = {t: tuple(sorted(s & grass) for s in groups) for t, groups in selected.items()}
    return cases, selected, projected


def leaves(text):
    return set(map(int, re.findall("[0-9]+", text)))


def main_trees(path):
    main = index((r for r in read(path) if r["panel"] == "main"), "gene")
    grass = leaves(main.pop("species")["tree"])
    groups = defaultdict(list)
    for name, r in main.items():
        check(leaves(r["tree"]) <= grass, "numeric leaf absent from main species tree")
        groups[name.split("_")[0]].append(name)
    split = {k for k, names in groups.items() if len(names) > 1}
    check(
        len(grass) == 429
        and len(main) == 331
        and split == {"4527", "5434", "5945", "5950"}
        and all(n in split or v == [n] for n, v in groups.items()),
        "check split marker IDs",
    )
    return grass, {key: main[key]["tree"] for key in groups if key not in split}


def visible(groups, panel):
    return all(not g.isdisjoint(panel) for g in groups)


def prepare(args, f):
    root = args.root
    pairs = {
        int(k): int(r["k3_row"])
        for k, r in index(read(root / "study/kew3_pair/pairs.tsv.gz"), "left").items()
    }
    check(len(pairs) == len(set(pairs.values())) == 7239, "G33 pair identity")
    grass, main = main_trees(args.trees)
    check(grass <= pairs.keys(), "non-G33 label")
    cases, full, projected = questions(root, set(pairs), grass)
    order = sorted(grass)
    local = {item: i for i, item in enumerate(order)}
    print(len(order), len(projected), len(main), file=f)
    for v in order:
        print(v, pairs[v], file=f)
    for groups in projected.values():
        for g in groups:
            print(len(g), *(local[i] for i in g), file=f)
    coverage = index(read(root / "study/g33/counts/coverage.tsv.gz"), "test")
    ledger = list(read(root / "study/kew3/numeric/ledger.tsv"))[1:]
    k3 = read(root / "study/kew3/numeric/topologies.tsv.gz")
    check(next(k3)["locus"] == "species", "expected species tree")
    loci = []
    for i, (r4, r3, rec) in enumerate(zip(read(args.kew4), k3, ledger, strict=True)):
        gene = r4["locus"]
        check(
            r3["locus"] == gene == rec["locus"]
            and i + 1 == int(rec["ordinal"])
            and digest(r3["tree"]) == rec["numeric_sha256"],
            "Kew locus ID/order/tree mismatch",
        )
        # Verify coordinates before masking to GPWG leaves. Kew4 uses left, not k4_row.
        a = leaves(r4["tree"])
        k = leaves(r3["tree"])
        b = {x for x, v in pairs.items() if v in k}
        c = a & b
        for t, groups in full.items():
            if visible(groups, c):
                actual = "M"
            else:
                actual = {
                    (True, True): "B",
                    (True, False): "K",
                    (False, True): "Z",
                    (False, False): ".",
                }[visible(groups, a), visible(groups, b)]
            check(coverage[t]["pattern"][i] == actual, "failed G33 visibility replay")
        if gene in main:
            loci.append((i, gene))
            print(main[gene], r4["tree"], r3["tree"], file=f)
    check(
        len(loci) == len(main) == 323 and {g for _, g in loci} == main.keys() and len(ledger) == 353,
        "changed common marker list",
    )
    f.seek(0)
    return order, cases, projected, loci


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--out", type=Path, required=True)
    for k in ("trees", "kew4", "counter"):
        parser.add_argument("--" + k, type=Path)
    parser.add_argument("--detail", metavar="TEST", help="read existing integer cells")
    parser.add_argument("--removed", type=int, default=0, help="left ID, zero for baseline")
    parser.add_argument("--check", type=Path, help="optional independent GPWG per-tree totals")
    args = parser.parse_args()
    if not args.detail and not all((args.trees, args.kew4, args.counter)):
        parser.error("give --trees, --kew4 and --counter to generate the audit")
    return args


def enumerate_counts(args, f, projected, loci):
    folder = args.out / "cells"
    folder.mkdir(exist_ok=True)
    totals = {}
    if args.check:
        genes = {k for _, k in loci}
        for r in read(args.check):
            if r["gene"] in genes and r["panel"] == "main":
                totals[r["test"], r["gene"]] = tuple(int(r[k]) for k in (*"xzyd", *DIRECTIONS))
    with table(args.out / "layout.tsv.gz", "test x z y d") as put:
        for test, groups in projected.items():
            put((test, *map(number_list, groups)))
    with table(args.out / "loci.tsv.gz", "ordinal gene") as put:
        for line in loci:
            put(line)
    with ExitStack() as stack:
        dest = {
            test: stack.enter_context(compressed(folder / (test + ".bin.gz"))) for test in projected
        }
        p = stack.enter_context(
            subprocess.Popen([args.counter.resolve()], stdin=f, stdout=subprocess.PIPE)
        )
        try:
            for _, gene in loci:
                for test, zones in projected.items():
                    step = BLOCK.size * (2 + sum(map(len, zones)))
                    block = p.stdout.read(4 * step)
                    check(len(block) == 4 * step, "short quartet stream")
                    if args.check:
                        check(
                            struct.unpack_from("<8I", block) == totals.pop((test, gene)),
                            "GPWG totals disagree for " + test + " " + gene,
                        )
                    common = BLOCK.unpack_from(block, step)
                    check(
                        common
                        == BLOCK.unpack_from(block, 2 * step)
                        == BLOCK.unpack_from(block, 3 * step),
                        "different samples among common panels",
                    )
                    dest[test].write(block)
            check(not p.stdout.read(1) and p.wait() == 0 and not totals, "incorrect quartet stream")
        finally:
            if p.poll() is None:
                p.kill()


def call(n, scale, sums, peaks):
    if n < 2:
        return "missing" if not n else "single"
    for k in range(3):
        if 2 * (sums[k] - peaks[k]) > (n - 1) * scale:
            return DIRECTIONS[k]
    return "mixed"


def profile(data, slot, entries, scale):
    """All integer arithmetic. Omit the largest locus share for each direction."""
    counts = [0, 0]
    totals = [0] * 4
    sums = [[0] * 4 for _ in range(2)]
    peaks = [[0] * 3 for _ in range(2)]
    for start, parity, den, smaller in entries:
        vector = BLOCK.unpack_from(data, start + slot)
        size = sum(vector)
        check(size == den or size == smaller, "invalid post-removal denominator")
        if not size:
            continue
        counts[parity] += 1
        matches = sums[parity]
        largest = peaks[parity]
        weight = scale // size
        for i, x in enumerate(vector):
            if x:
                totals[i] += x
                q = weight * x
                matches[i] += q
                if i != 3 and largest[i] < q:
                    largest[i] = q
    n = sum(counts)
    s = [x + y for x, y in zip(*sums)]
    p = [max(x, y) for x, y in zip(*peaks)]
    check(sum(s) == n * scale, "normalization")
    vote = call(n, scale, s, p)
    halves = tuple(v for j in range(2) for v in (call(counts[j], scale, sums[j], peaks[j]), counts[j]))
    shares = [str(Fraction(x, n * scale)) if n else "" for x in s]
    low = [str(Fraction(s[k] - p[k], (n - 1) * scale)) if n >= 2 else "" for k in range(3)]
    return (n, vote, *halves, *totals, *shares, *low)


def score(args, projected, loci):
    columns = (
        "scope side test removed zone usable vote half0 n0 half1 n1 count_xz count_xy count_yz "
        "count_u share_xz share_xy share_yz share_u min_xz min_xy min_yz"
    )
    votes = defaultdict(dict)
    with table(args.out / "votes.tsv.gz", columns) as put:
        for test, zones in projected.items():
            data = gzip.decompress((args.out / "cells" / (test + ".bin.gz")).read_bytes())
            stride = (sum(map(len, zones)) + 2) * BLOCK.size
            check(len(data) == 4 * len(loci) * stride, "wrong binary size")
            for mode, (scope, side) in enumerate(SOURCES):
                entries = [[] for _ in range(5)]
                denominators = set()
                for i, (ordinal, _) in enumerate(loci):
                    start = (4 * i + mode) * stride
                    sizes = BLOCK.unpack_from(data, start)
                    den = math.prod(sizes)
                    if den:
                        denominators.add(den)
                    for j, size in enumerate((*sizes, 0)):
                        smaller = den - den // size if size else den
                        if smaller:
                            denominators.add(smaller)
                        entries[j].append((start, ordinal % 2, den, smaller))
                scale = math.lcm(*denominators)
                j = 1
                for zone, items in [(-1, [0]), *enumerate(zones)]:
                    for left in items:
                        values = profile(data, j * BLOCK.size, entries[zone], scale)
                        j += 1
                        put((scope, side, test, left, "xzyd"[zone] if left else "-", *values))
                        votes[scope, side, test][left] = values[:2]
    return votes


def aliases(projected):
    """Changing the order by a double transposition preserves all directions."""
    same = defaultdict(list)
    for test, (x, z, y, d) in projected.items():
        key = min((x, z, y, d), (z, x, d, y), (y, d, x, z), (d, y, z, x))
        same[tuple(tuple(z) for z in key)].append(test)
    return {test: min(values) for values in same.values() for test in values}


def candidates(args, order, cases, projected, votes):
    old = index(read(args.root / "study/g33/results/decisions.tsv.gz"), "node")
    questions = defaultdict(list)
    equivalents = aliases(projected)
    roles = set()
    for r in cases:
        questions[r["node"]].extend(r[p] for p in WINDOWS)
        roles.update(r[p] for p in WINDOWS)
    fields = (
        "scope side node removed mn mn_working mn_strict questions measured missing single mixed "
        "xz xy yz judgment changed counter_changed"
    )
    with table(args.out / "nodes.tsv.gz", fields) as put:
        for scope, side in SOURCES:
            for node, tests in questions.items():
                ref = old[node]
                check(3 * int(ref["opponents"]) == len(tests), "lost G33 opponents")
                cells = [votes[scope, side, t] for t in tests if t in projected]
                for left in [0, *order] if cells else [0]:
                    flags = Counter(v.get(left, v[0])[1] for v in cells)
                    flags["missing"] += len(tests) - len(cells)
                    check(sum(flags.values()) == len(tests), "unclassified observation")
                    covered = len(tests) - flags["missing"]
                    negative = bool(flags["xy"] or flags["yz"])
                    status = (
                        "counter"
                        if negative
                        else "supports"
                        if flags["xz"] == len(tests)
                        else "insufficient"
                        if covered
                        else "missing"
                    )
                    if left == 0:
                        baseline = status
                    put(
                        (
                            scope,
                            side,
                            node,
                            left,
                            ref["MN"],
                            ref["MN_working"],
                            ref["MN_strict"],
                            len(tests),
                            covered,
                            *(flags[k] for k in ("missing", "single", "mixed", "xz", "xy", "yz")),
                            status,
                            int(status != baseline),
                            int(negative != (baseline == "counter")),
                        )
                    )
    fields = "scope side test alias primary removed before n_before after n_after"
    with table(args.out / "changes.tsv.gz", fields) as put:
        for (scope, side, test), values in votes.items():
            n_before, before = values[0]
            check(values == votes[scope, side, equivalents[test]], "equivalent questions diverged")
            for left, (n, after) in values.items():
                check(n <= n_before, "deletion increased visibility")
                if (scope, side) == ("common", "main"):
                    check(
                        n
                        == votes["common", "k4", test][left][0]
                        == votes["common", "k3", test][left][0]
                        and n <= votes["native", "main", test][left][0],
                        "changed common visibility",
                    )
                if before != after:
                    put(
                        (
                            scope,
                            side,
                            test,
                            equivalents[test],
                            int(test in roles),
                            left,
                            before,
                            n_before,
                            after,
                            n,
                        )
                    )
    info = {
        "nodes": len(questions),
        "contexts": len(cases),
        "nodes_with_base": len({r["node"] for r in cases if r["base"] in projected}),
        "visible_contexts": {p: sum(r[p] in projected for r in cases) for p in (*WINDOWS, "common")},
        "primary_tests": len(roles & projected.keys()),
        "primary_up_to_double_swap": len({equivalents[t] for t in roles if t in projected}),
        "all_tests": len(projected),
        "all_up_to_double_swap": len(set(equivalents.values())),
        "grass_leaves": len(order),
        "sides": {},
    }
    nodes = list(read(args.out / "nodes.tsv.gz"))
    for source in SOURCES:
        flips = Counter()
        initial = Counter()
        for test in projected:
            v = votes[(*source, test)]
            x = v[0][1]
            initial[x] += 1
            flips.update(x + "->" + y for _, y in v.values() if x != y)
        rows = [r for r in nodes if (r["scope"], r["side"]) == source]
        info["sides"]["/".join(source)] = {
            "initial_tests": dict(initial),
            "changes": dict(flips),
            "initial_nodes": dict(Counter(r["judgment"] for r in rows if r["removed"] == "0")),
            "node_changes": dict(Counter(r["node"] for r in rows if r["changed"] == "1")),
            "counter_changes": [
                [r["node"], int(r["removed"]), r["judgment"]]
                for r in rows
                if r["counter_changed"] == "1"
            ],
        }
    (args.out / "summary.json").write_text(
        json.dumps(info, indent=2, sort_keys=True) + "\n", encoding="ascii"
    )


def detail(args):
    key = args.detail
    zones = index(read(args.out / "layout.tsv.gz"), "test")[key]
    order = [0, *[int(i) for k in "xzyd" for i in zones[k].split(",")]]
    position = order.index(args.removed) + 1
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["ordinal", "gene", "scope", "side", "removed", "xz", "xy", "yz", "unresolved"])
    with gzip.open(args.out / "cells" / (key + ".bin.gz"), "rb") as f:
        for row in read(args.out / "loci.tsv.gz"):
            for source in SOURCES:
                block = f.read((1 + len(order)) * BLOCK.size)
                writer.writerow(
                    (
                        row["ordinal"],
                        row["gene"],
                        *source,
                        args.removed,
                        *BLOCK.unpack_from(block, position * BLOCK.size),
                    )
                )
        check(not f.read(1), "trailing counts")


def main():
    args = arguments()
    csv.field_size_limit(1 << 22)
    if args.detail:
        detail(args)
        return
    check(sys.byteorder == "little", "counter stream requires a little-endian host")
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryFile("w+", dir=args.out) as stream:
        order, cases, projected, loci = prepare(args, stream)
        enumerate_counts(args, stream, projected, loci)
    votes = score(args, projected, loci)
    candidates(args, order, cases, projected, votes)


if __name__ == "__main__":
    main()
