"""G36 exact joint histograms from frozen numerical trees. Python 3.11+."""

import argparse
import csv
import gzip
import io
import json
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import contextmanager
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

VERSIONS = ("1.1", "2.1", "3.0", "4.0")
MODES = ("134", "234", "234x", "1234", "1234x")
ALPHABET = "ABCU"
FOCUS = "g33-e951c44c1b2590d269b8"
NUMERIC = "f266e13a4868ebb4d48e21e283af3f4b144fe553856bee4d62d5337610b1c013"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    method = gzip.open if path.suffix == ".gz" else open
    with method(path, "rt", encoding="ascii", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


@contextmanager
def table(path, fields):
    with (
        path.open("wb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream,
        io.TextIOWrapper(stream, encoding="ascii", newline="") as f,
    ):
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        yield writer.writerow


def serial(s):
    return ",".join(map(str, sorted(s)))


def digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def layout(study):
    pairs = {int(r["left"]): r["runs"] for r in rows(study / "kew3_pair/pairs.tsv.gz")}
    universe = set(pairs)
    approved = {"3.0": universe, "4.0": universe, "1.1": set(), "2.1": set()}
    revised = set()
    for r in rows(study / "older_kew/identity/accepted.tsv.gz"):
        i = int(r["left"])
        v = r["version"]
        check(pairs[i] == r["runs"] and i not in approved[v], "unregistered old material")
        approved[v].add(i)
        if v == "2.1" and r["correction_list"] == "1":
            revised.add(i)
    check(
        tuple(len(approved[v]) for v in VERSIONS) == (1565, 6099, 7239, 7239) and len(revised) == 37,
        "material scope",
    )
    issues = {r["test"]: r for r in rows(study / "g34/results/queries.tsv") if r["part"] == "all"}
    check(
        len(issues) == 50 and sum(int(r["M_opposed"]) for r in issues.values()) == 25, "original rows"
    )
    zones = {}
    for r in rows(study / "g33/inputs/matrix.tsv.gz"):
        key = r["test"]
        if key not in issues:
            continue
        x, z, y, d = ({int(i) for i in r[k].split(",") if i} for k in "xzyd")
        check(r["mode"] in ("include", "exclude"), "G33 outer key")
        if r["mode"] == "exclude":
            d = universe - (x | z | y | d)
        groups = (x, z, y, d)
        check(
            (x | z | y | d) <= universe
            and sum(map(len, groups)) == len(x | z | y | d)
            and key == "g33-" + digest("|".join(map(serial, groups)))[:20]
            and key not in zones,
            "G33 ordered partition",
        )
        zones[key] = groups
    check(zones.keys() == issues.keys(), "unregistered G34 test")
    return approved, revised, zones, issues


def trees(study):
    data = study / "g36/inputs/trees.tsv.gz"
    with gzip.open(data, "rb") as f:
        h = sha256()
        while block := f.read(1 << 20):
            h.update(block)
        check(h.hexdigest() == NUMERIC, "changed projected trees")
    current = []
    for row, meta in zip(rows(data), rows(study / "g36/inputs/ledger.tsv.gz"), strict=True):
        check(
            row["version"] == meta["version"] == VERSIONS[len(current)] and row["gene"] == meta["gene"],
            "tree order",
        )
        current.append((row, meta))
        if len(current) == 4:
            check(len({r["gene"] for r, _ in current}) == 1, "nonmatching locus IDs")
            yield current
            current = []
    check(not current, "partial locus")


def feed(study, f, zones, revised):
    print(len(zones), len(revised), *sorted(revised), file=f)
    for key, groups in zones.items():
        print(key, file=f)
        for g in groups:
            print(len(g), *sorted(g), file=f)
    for group in trees(study):
        print(group[0][0]["gene"], *(r["tree"] for r, _ in group), file=f)
    f.seek(0)


def registration(group, approved, revised):
    """Independent unordered leaf and provenance checks, including the empty projection."""
    present = {}
    missing = []
    empty = []
    for r, meta in group:
        v = r["version"]
        key = v[0]
        leaves = list(map(int, re.findall("[0-9]+", r["tree"])))
        observed = set(leaves)
        check(
            observed <= approved[v]
            and len(observed) == len(leaves) == int(meta["used"])
            and digest(r["tree"]) == meta["numeric_sha256"]
            and digest(serial(observed)) == meta["left_sha256"],
            "bad projected tree extent",
        )
        present[key] = observed
        check(meta["missing_file"] in ("0", "1"), "missing-file indicator")
        if meta["missing_file"] == "1":
            check(r["tree"] == ".", "used missing source")
            missing.append(key)
        elif not observed:
            check(
                (v, r["gene"], meta["original_tips"], r["tree"]) == ("1.1", "6514", "619", "."),
                "unexpected empty projection",
            )
            empty.append(key)
    masks = {}
    for mode in MODES:
        ids = mode.rstrip("x")
        common = set.intersection(*(present[v] for v in ids))
        if mode.endswith("x"):
            common -= revised
        masks[mode] = common
    return masks, missing, empty


def edge_vote(text, quartet):
    """Directly read all 2:2 edge splits, with no LCA or precomputed tree index."""
    flags = {tip: 1 << i for i, tip in enumerate(quartet)}
    stack = [0]
    splits = set()
    for token in re.findall(r"[0-9]+|[()]", text):
        if token == "(":
            stack.append(0)
        elif token == ")":
            below = stack.pop()
            stack[-1] |= below
            if below.bit_count() == 2:
                splits.add(min(below, 15 ^ below))
        else:
            stack[-1] |= flags.get(int(token), 0)
    check(stack == [15] and len(splits) <= 1, "induced quartet")
    return {3: "A", 5: "B", 6: "C"}[splits.pop()] if splits else "U"


def decode(text, n):
    hist = Counter()
    for entry in text.split(",") if text else ():
        key, count = entry.split(":")
        check(
            len(key) == n and set(key) <= set(ALPHABET) and key not in hist and int(count) > 0,
            "bad cell",
        )
        hist[key] = int(count)
    check(list(hist) == sorted(hist), "unordered cells")
    return hist


def old_counts(study):
    cells = dict(zip(ALPHABET, ("xz", "xy", "yz", "u"), strict=True))
    counts = {}
    for row in rows(study / "g34/inputs/matched.tsv.gz"):
        key = row["gene"], row["test"]
        # G34 left is 4.0 and right is 3.0; here the suffix is 3.0,4.0.
        check(key not in counts, "duplicate G34 row")
        counts[key] = Counter(
            {a + b: int(row[cells[b] + "_" + cells[a]]) for a, b in product(ALPHABET, repeat=2)}
        )
        check(counts[key].total() == int(row["n"]), "G34 total")
    check(len(counts) == 353 * 50, "G34 rows")
    return counts


def project(histogram, positions):
    marginal = Counter()
    for word, n in histogram.items():
        marginal["".join(word[i] for i in positions)] += n
    return marginal


def deduplicate(mode, gene, groups, put, rollup):
    """Group every 4-version quartet by all tests where it occurs."""
    memberships = defaultdict(int)
    unordered = defaultdict(int)
    names = sorted(groups)
    total = 0
    for i, test in enumerate(names):
        for quartet in product(*groups[test]):
            memberships[quartet] |= 1 << i
            unordered[tuple(sorted(quartet))] |= 1 << i
            total += 1
    for label, counts in (("ordered", memberships), ("unordered", unordered)):
        rollup[mode][label] += len(counts)
        for mask, n in sorted(Counter(counts.values()).items()):
            where = ",".join(t for i, t in enumerate(names) if mask & (1 << i))
            put((mode, gene, label, where, n))
    check(sum(i.bit_count() for i in memberships.values()) == total, "ordered reuse count")
    return total


def record_scores(hist, codes, ordinal, store, key):
    if not hist:
        return
    marginal = []
    for i in range(len(codes)):
        votes = project(hist, [i])
        marginal.append(tuple(Fraction(votes[label], hist.total()) for label in ALPHABET))
    store[key].append((ordinal % 2, marginal))


def vote(vectors):
    n = len(vectors)
    if not n:
        return ("missing", *[""] * 7)
    means = tuple(sum(q) / n for q in zip(*vectors, strict=True))
    if n == 1:
        return ("single", *means, *[""] * 3)
    low = tuple((v * n - max(q[i] for q in vectors)) / (n - 1) for i, v in enumerate(means[:3]))
    result = next((key for key, p in zip(("xz", "xy", "yz"), low, strict=True) if 2 * p > 1), "mixed")
    return result, *means, *low


def summaries(out, issues, store):
    cols = [
        "mode",
        "test",
        "M_opposed",
        "version",
        "usable",
        "vote",
        "xz",
        "xy",
        "yz",
        "u",
        "min_xz",
        "min_xy",
        "min_yz",
        "n0",
        "half0",
        "n1",
        "half1",
    ]
    with table(out / "votes.tsv.gz", cols) as put:
        for mode in MODES:
            for test in sorted(issues):
                data = store[mode, test]
                for i, code in enumerate(mode.rstrip("x")):
                    v = vote([rows[i] for _, rows in data])
                    halves = []
                    for k in (0, 1):
                        half = [rows[i] for parity, rows in data if k == parity]
                        halves.extend((len(half), vote(half)[0]))
                    put(
                        (
                            mode,
                            test,
                            issues[test]["M_opposed"],
                            VERSIONS[int(code) - 1],
                            len(data),
                            *v,
                            *halves,
                        )
                    )


def check_rows(study, out, stream, approved, revised, zones, issues):
    stats = {mode: Counter() for mode in MODES}
    scores = defaultdict(list)
    original = old_counts(study)
    order = list(dict.fromkeys(gene for gene, _ in original))
    check(len(order) == 353, "G34 locus count")
    omissions = Counter()
    cells = ["mode", "gene", "test", "x", "z", "y", "d", "counts"]
    reuse = ["mode", "gene", "identity", "tests", "n"]
    detail = ["gene", "test", "x", "z", "y", "d", "word"]
    flags = ["gene", "missing_files", "empty_projections"]
    with (
        table(out / "audit.tsv.gz", cells) as put,
        table(out / "reuse.tsv.gz", reuse) as overlap,
        table(out / "example.tsv.gz", detail) as focus,
        table(out / "input_status.tsv.gz", flags) as status,
    ):
        for ordinal, group in enumerate(trees(study)):
            gene = group[0][0]["gene"]
            check(order[ordinal] == gene, "different locus order from G34")
            masks, missing, empty = registration(group, approved, revised)
            omissions.update(missing)
            omissions["projected_empty"] += len(empty)
            status((gene, ",".join(missing), ",".join(empty)))
            combinations = {k: {} for k in ("1234", "1234x")}
            words = Counter()
            raw_examples = set()
            for test, groups in zones.items():
                baseline = original.pop((gene, test))
                per_test = {}
                for mode in MODES:
                    while True:
                        line = stream.readline().rstrip("\n").split("\t")
                        if line[0] != "w":
                            break
                        _, locus, name, x, z, y, d, word = line
                        q = tuple(map(int, (x, z, y, d)))
                        check(
                            locus == gene
                            and test == name == FOCUS
                            and q not in raw_examples
                            and all(
                                v in g and v in masks["1234"] for v, g in zip(q, groups, strict=True)
                            ),
                            "invalid example",
                        )
                        check(
                            word == "".join(edge_vote(r["tree"], q) for r, _ in group),
                            "example does not match edge splits",
                        )
                        raw_examples.add(q)
                        words[word] += 1
                        focus(line[1:])
                    check(line[:3] == [mode, gene, test], "wrong result key")
                    counts = decode(line[-1], len(mode.rstrip("x")))
                    visible = tuple(s & masks[mode] for s in groups)
                    sizes = tuple(map(len, visible))
                    check(
                        sizes == tuple(map(int, line[3:7])) and counts.total() == prod(sizes),
                        "wrong coverage or denominator",
                    )
                    check(project(counts, (-2, -1)) <= baseline, "G34 cell underflow")
                    if mode.endswith("x"):
                        check(counts <= per_test[mode[:-1]], "withdrawal added quartets")
                    if mode in combinations:
                        if all(sizes):
                            combinations[mode][test] = visible
                        suffix = "x" if mode.endswith("x") else ""
                        check(
                            project(counts, (0, 2, 3)) <= per_test["134"]
                            and project(counts, (1, 2, 3)) <= per_test["234" + suffix],
                            "four-version marginal",
                        )
                    per_test[mode] = counts
                    stats[mode].update(rows=1, usable=int(bool(counts)), quartets=counts.total())
                    record_scores(counts, mode.rstrip("x"), ordinal, scores, (mode, test))
                    put(line)
                if test == FOCUS:
                    check(words == per_test["1234"], "incomplete examples")
            for mode, hits in combinations.items():
                total = deduplicate(mode, gene, hits, overlap, stats)
                stats[mode]["individually_enumerated"] += total
    check(stream.readline() == "" and not original, "unconsumed joint rows")
    check(omissions == Counter({"1": 6, "2": 2, "projected_empty": 1}), "unexpected omissions")
    for mode in ("1234", "1234x"):
        check(stats[mode]["individually_enumerated"] == stats[mode]["quartets"], "material total")
    summaries(out, issues, scores)
    (out / "summary.json").write_text(
        json.dumps(stats, sort_keys=True, indent=2) + "\n", encoding="ascii"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--counter", type=Path, required=True)
    parser.add_argument("--direct", action="store_true", help="also visit every matching D in 234")
    args = parser.parse_args()
    study = args.root / "study"
    args.out.mkdir(parents=True, exist_ok=True)
    approved, revised, zones, issues = layout(study)
    command = [args.counter.resolve()] + (["--direct"] if args.direct else [])
    with tempfile.TemporaryFile("w+", dir=args.out) as f:
        feed(study, f, zones, revised)
        with subprocess.Popen(
            command, stdin=f, stdout=subprocess.PIPE, text=True, encoding="ascii"
        ) as proc:
            try:
                check_rows(study, args.out, proc.stdout, approved, revised, zones, issues)
                check(proc.wait() == 0, "enumerator failed")
            finally:
                if proc.poll() is None:
                    proc.kill()


if __name__ == "__main__":
    main()
