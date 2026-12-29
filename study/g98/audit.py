"""G98. Independent path-intersection check by parsing original trees, no pruning."""

import csv
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
MODES = {
    "base": (6174, 8086),
    "change_L": (6175, 8086),
    "change_e": (6174, 8085),
    "both": (6175, 8085),
}


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(value):
    if not value:
        raise ValueError("independent mismatch")


def examine(raw, reference):
    chain = []
    links = {}
    lengths = {}
    degree = Counter()
    for part in re.findall(r"\(|\)[^,();]*|[^(),;]+", raw.strip()):
        if part == "(":
            if chain:
                degree[chain[-1]] += 1
            chain.append(len(degree))
            degree[chain[-1]] = int(len(chain) > 1)
        elif part.startswith(")"):
            n = chain.pop()
            if chain:
                lengths[n] = Decimal(part[1:].split(":")[0])
        else:
            degree[chain[-1]] += 1
            key = part.split(":")[0].split("_")[-1]
            if key in reference:
                check(reference[key] not in links)
                links[reference[key]] = set(chain)
    check(not chain and min(degree.values()) >= 2)

    def path(a, b):
        return links[a] ^ links[b]

    def score(l, r, e, c):
        edges = [path(l, r) & path(e, c), path(l, e) & path(r, c), path(l, c) & path(r, e)]
        if not any(edges):
            return "U", 0, None
        check(edges.count(set()) == 1)
        (middle,) = {tuple(sorted(z)) for z in edges if z}
        return "ABC"[edges.index(set())], len(middle), max(lengths[i] for i in middle)

    trunk = path(8086, 8085)
    pos = {k: len(path(8086, k) & trunk) for k in links if k not in (8086, 8085)}
    ranks = {k: i - min(pos.values()) for k, i in pos.items()}
    # An original two-tip side has a single path vertex with exactly one branch off this path.
    common = links[8086] & links[8085]
    spine = trunk | {max(common)}
    isolated = sum(degree[i] - 2 for i in spine) == 1
    # A projected split exists if every other retained tip approaches this same off-path edge.
    projected = bool(set.intersection(*(path(8086, k) - trunk for k in pos)))
    return score, ranks, isolated, projected


def audit(folder):
    path = HERE / "results"
    reference = {r["source"]: int(r["k3"]) for r in read(STUDY / "g95/results/references.tsv")}
    ledger = {r["locus"]: r for r in read(STUDY / "kew3/numeric/ledger.tsv")}
    tested = {(r["locus"], int(r["R"]), int(r["C"])): r for r in read(path / "quartets.tsv")}
    values = defaultdict(lambda: defaultdict(list))
    for row in read(path / "paths.tsv"):
        k = row["locus"]
        src = ledger[k]
        raw = (folder / src["source"]).read_bytes()
        check(sha256(raw).hexdigest() == src["source_sha256"])
        score, rank, isolated, projected = examine(raw.decode("utf-8-sig"), reference)
        check(isolated == int(row["isolated"]) and projected == int(row["projected_pair"]))
        check(rank == {int(q.split(":")[0]): int(q.split(":")[1]) for q in row["rank"].split(",")})
        changes = Counter()
        for gene, r, c in [x for x in tested if x[0] == k]:
            record = tested.pop((gene, r, c))
            ceilings = []
            directions = []
            for mode, (l, e) in MODES.items():
                v, n, s = score(l, r, e, c)
                check(
                    v == record[mode]
                    and n == int(record[mode + "_edges"])
                    and (str(s) if s is not None else "") == record[mode + "_max"]
                )
                values[mode][int(row["position"])].append(s if v == "C" else Decimal(-1))
                directions.append(v)
                ceilings.append(s)
            if len(set(directions)) > 1:
                check(str(min(ceilings)) == record["ceiling"])
                changes[r, c] += 1
        check(len(changes) == int(row["changed"]))
    check(not tested)
    for row in read(path / "thresholds.tsv"):
        h = Decimal(row["hi_closed"])
        score = {
            k: Fraction(sum(s >= h for s in v), len(v)) for k, v in values[row["mode"]].items()
        }
        passes = True
        for key, j in [("all", None), ("odd", 1), ("even", 0)]:
            group = [v for k, v in score.items() if j is None or k % 2 == j]
            lower = min((sum(group) - z) / (len(group) - 1) for z in group)
            check(
                lower == Fraction(row["min_" + key])
                and sum(group) / len(group) == Fraction(row["mean_" + key])
            )
            passes &= lower > Fraction(1, 2)
        check(passes == int(row["pass_C"]))
    print("G98 original-tree paths and thresholds verified")


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
