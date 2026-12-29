"""G101 audit. Compare unpruned paths on both releases and all eligible terminal pairs."""

import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
RESULTS = HERE / "results"


def check(value):
    if not value:
        raise ValueError("G101 discrepancy")


def read(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def paths(raw, index):
    stack = []
    edges = {}
    token = re.compile(rb"\(|\)|(?<=[(,])[^,:();]+")
    for m in token.finditer(raw):
        label = m[0]
        if label == b"(":
            stack.append(m.start())
        elif label == b")":
            stack.pop()
        else:
            i = index(label)
            if i is not None:
                check(i not in edges)
                edges[i] = set(stack)
    check(not stack)
    return edges


def vote(edges, r, e):
    if not {6175, 10115, r, e} <= edges.keys():
        return ""

    def d(a, b):
        return len(edges[a] ^ edges[b])

    sums = [d(6175, r) + d(e, 10115), d(6175, e) + d(r, 10115), d(6175, 10115) + d(r, e)]
    check(sums.count(max(sums)) >= 2)
    return "U" if len(set(sums)) == 1 else "ABC"[sums.index(min(sums))]


def verify(source):
    labels = read(RESULTS / "references.tsv")
    early = {
        r["leaf_sha256"]: r["identifier"]
        for r in read(STUDY / "older_kew/identity/audit.tsv.gz")
        if r["version"] == "2.1" and r["terminal"] == "unique"
    }
    match = {r["source"]: int(r["k3"]) for r in labels if r["version"] == "2.1" and r["row"]}
    check(len(match) == 8)
    oldf = {r["gene"]: r for r in read(STUDY / "g36/originals.tsv") if r["release"] == "2.1"}
    oldled = read(RESULTS / "ledger.tsv")
    actual = {
        (r["locus"], int(r["R"]), int(r["e"])): (r["old"], r["new"])
        for r in read(RESULTS / "calls.tsv")
    }
    expected = {(r["locus"], int(r["R"])): r["pattern"] for r in read(RESULTS / "pairs.tsv")}
    groups = defaultdict(lambda: defaultdict(Counter))
    with gzip.open(STUDY / "kew3/numeric/topologies.tsv.gz", "rb") as f:
        next(f)
        next(f)
        for pos, (line, reg) in enumerate(zip(f, oldled, strict=True)):
            gene, raw = line.strip().split(b"\t")
            k = gene.decode()
            check(
                k == reg["locus"]
                and pos == int(reg["position"])
                and (k in oldf) == bool(int(reg["has_file"]))
            )
            old = {}
            if k in oldf:
                b = (source / ("2.1-" + k + ".tree")).read_bytes()
                check(sha256(b).hexdigest() == oldf[k]["sha256"])
                old = paths(b, lambda z: match.get(early.get(sha256(z).hexdigest())))
            new = paths(raw, lambda z: int(z) if int(z) in match.values() else None)
            for col, tips in [("old", old), ("new", new)]:
                check(reg[col] == ",".join(map(str, sorted(tips))))
            for r in (2825, 4583, 6946, 9694):
                both = {
                    (v, e): vote(tips, r, e)
                    for (v, tips), e in product([("2.1", old), ("3.0", new)], (8086, 8085))
                }
                if all(both.values()):
                    check(expected.pop((k, r)) == "".join(both.values()))
                for e in (8086, 8085):
                    outcomes = both["2.1", e], both["3.0", e]
                    check(actual.pop((k, r, e)) == outcomes)
                    if not all(outcomes):
                        continue
                    name = "runs" if e == 8085 else "transcript"
                    for kind in [name, "paired_" + name] if all(both.values()) else [name]:
                        for v in ("2.1", "3.0"):
                            for half in ("all", "odd" if pos % 2 else "even"):
                                groups[kind, v, half][pos][both[v, e]] += 1
    check(not expected and not actual)
    for row in read(RESULTS / "grades.tsv"):
        counts = groups.pop((row["kind"], row["version"], row["part"]))
        check(len(counts) == int(row["n"]))
        for k in "ABCU":
            votes = [Fraction(r[k], sum(r.values())) for r in counts.values()]
            check(format(float(sum(votes) / len(votes)), ".15g") == row["mean_" + k])
            if k != "U":
                low = min((sum(votes) - v) / (len(votes) - 1) for v in votes)
                check(
                    format(float(low), ".15g") == row["min_" + k]
                    and (low > Fraction(1, 2)) == (k == row["vote"])
                )
    check(not groups)
    print("G101 ledger, calls, joint patterns and all profiles verified")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
