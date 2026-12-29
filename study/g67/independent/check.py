"""Replay G67 using splits on raw numeric Newick and exact fractions."""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "results"


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig"
    ) as f:
        yield from csv.DictReader(f, delimiter="\t")


def project(newick, tipmask):
    stack = [0]
    parts = set()
    for x in re.findall(r"[()]|\d+", newick):
        if x == "(":
            stack.append(0)
        elif x == ")":
            group = stack.pop()
            stack[-1] |= group
            if group and group & (group - 1):
                parts.add(group)
        elif x in tipmask:
            stack[-1] |= tipmask[x]
    assert len(stack) == 1
    return stack[0], parts


def test_splits(trees, groups):
    ids = {r["tip"]: 1 << j for j, r in enumerate(read(HERE / "counts/materials.tsv"))}
    for panel in sorted({p for p, _ in groups}):
        for r in read(trees / panel / "topologies.tsv.gz"):
            present, parts = project(r["tree"], ids)
            for row in groups.pop((panel, r["locus"])):
                roles = "LReC"
                a, b, c, d = (ids[row[j]] for j in roles)
                missing = "".join(j for j in roles if not present & ids[row[j]])
                assert row["missing"] == missing
                if missing:
                    assert not row["vote"]
                    continue
                mask = a | b | c | d
                restrict = {part & mask for part in parts}
                states = [
                    x
                    for x, pair in zip("ABC", (a | b, a | c, a | d))
                    if pair in restrict or pair ^ mask in restrict
                ]
                assert len(states) <= 1 and row["vote"] == (
                    states[0] if states else "U"
                )
    assert not groups


def assess(values):
    if len(values) < 2:
        return "single" if values else "missing"
    for x in "ABC":
        w = [Fraction(v.count(x), len(v)) for v in values]
        t = sum(w)
        if all(2 * (t - u) > len(w) - 1 for u in w):
            return x
    return "mixed"


def main(trees):
    if not __debug__:
        raise RuntimeError("requires python without -O")
    groups = defaultdict(list)
    table = defaultdict(lambda: defaultdict(dict))

    def key(r):
        return tuple(r[k] for k in ("panel", "node", "block", "record"))

    for r in read(HERE / "counts/quartets.tsv.gz"):
        groups[r["panel"], r["locus"]].append(r)
        table[key(r)][r["R"]][int(r["position"])] = r["vote"]
    decisions = defaultdict(dict)
    for r in read(OUT / "subsets.tsv"):
        block = table[key(r)]
        subset = frozenset(r["kept"].split(","))
        assert subset and subset <= block.keys()
        assert subset not in decisions[key(r)]
        data = {i: "".join(block[x][i] for x in subset) for i in range(353)}
        for j, num, letter in (
            (None, "n", "vote"),
            (0, "n0", "half0"),
            (1, "n1", "half1"),
        ):
            vals = [v for i, v in data.items() if v and (j is None or i % 2 == j)]
            assert int(r[num]) == len(vals) and r[letter] == assess(vals)
        vote = r["vote"]
        result = vote if vote in ("B", "C") and vote == r["half0"] == r["half1"] else ""
        assert r["direction"] == result
        decisions[key(r)][subset] = result
    assert decisions.keys() == table.keys()
    allowed = defaultdict(set)
    for (p, n, b, m), options in decisions.items():
        full = max(options, key=len)
        assert len(options) == 2 ** len(full) - 1
        v = options[full]
        if not v:
            continue
        allowed[p, "native"].add((n, b, m))
        if all(x == v for s, x in options.items() if len(s) == len(full) - 1):
            allowed[p, "testable"].add((n, b, m))
            if len(full) > 1:
                allowed[p, "required"].add((n, b, m))
        if set(options.values()) == {v}:
            allowed[p, "subsets"].add((n, b, m))
    graph = defaultdict(list)
    for r in read(HERE.parent / "g61/results/edges.tsv.gz"):
        if r["mask"] == "0" and r["window"] == "native":
            graph[r["panel"]].append(
                {
                    (r[k + "node"], r[k + "block"])
                    for k in ("", "other_")
                    if r[k + "action"] == "in"
                }
            )
    for r in read(OUT / "summary.tsv"):
        p = r["panel"]
        base = p if p.startswith("z24-") else "z24-loci"
        exclude = {(n, b) for n, b, _ in allowed[base, "native"]} - {
            (n, b) for n, b, _ in allowed[base, r["rule"]]
        }
        assert int(r["remaining"]) == sum(not e & exclude for e in graph[p])
    if trees:
        test_splits(trees, groups)
    print(
        len(table),
        "series;",
        sum(map(len, decisions.values())),
        "subsets; splits checked:",
        bool(trees),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--trees", type=Path)
    main(p.parse_args().trees)
