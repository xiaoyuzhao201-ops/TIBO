"""Verify G59 directly from unpruned Kew trees by distances and literal leave-one-out means."""

import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from os.path import commonprefix
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
SOURCE = HERE.parent / "counts"
RESULTS = HERE.parent / "results"
CODES = {
    "C": "ERR4180004",
    "48": "ERR2109153",
    "50": "ERR2109155",
    "51": "ERR2109156",
    "52": "ERR1211085",
    "X": "ERR4180185",
    "S": "SRR18139173",
    "Q": "BYQM",
    "P": "SRR18139167",
    "P2": "ERR2109151",
    "Z": "ERR4180097",
}
ORDER = (48, 50, 51, 52)
METHODS = ("x1", "x2", "x3", "s3")
SIDE = "ABCU"
TOKEN = re.compile(r"""[()]|(?<=[(,])[^():,;\s\[\]'"]+""")
RUN = re.compile(r"[DES]RR[0-9]+")


def check(ok, text):
    if not ok:
        raise ValueError(text)


def rows(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def table(d, name):
    filename = name + ".tsv" + ("" if name == "grades" else ".gz")
    path = d / filename
    raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
    meta = json.loads((d / "manifest.json").read_text())[filename]
    check(
        sha256(raw).hexdigest() == meta["sha256"] and len(raw) == meta["bytes"], "changed archive"
    )
    return rows(path)


def paths(raw, targets):
    """Retain the ancestor path to every full terminal. No pruning or edge splits."""
    text = raw.decode("utf-8-sig")
    path = []
    paths = {}
    count = Counter()
    leaves = 0
    index = 0
    for token in TOKEN.findall(text):
        if token == "(":
            index += 1
            path.append(index)
        elif token == ")":
            path.pop()
        else:
            leaves += 1
            fields = token.split("_")
            last = fields[-1]
            if last not in targets and not (set(fields) & targets):
                continue
            matches = [word for word in fields if word in targets or RUN.fullmatch(word)]
            count.update(matches)
            if len(matches) == 1 and matches[0] == last and len(fields) > 1:
                paths[last] = tuple(path), token
    check(not path and leaves == text.count(",") + 1, "invalid tip scan")
    return {k: v for k, v in paths.items() if count[k] == 1 and k in targets}


def direction(tips, a, b, c, d):
    check(len({a, b, c, d}) == 4, "not four independent tip names")
    if not {a, b, c, d} <= tips.keys():
        return "-"

    def dist(x, y):
        p, q = tips[x][0], tips[y][0]
        return len(p) + len(q) + 2 - 2 * len(commonprefix([p, q]))

    sums = [dist(a, b) + dist(c, d), dist(a, c) + dist(b, d), dist(a, d) + dist(b, c)]
    check(sums.count(max(sums)) >= 2, "not an additive tree metric")
    return "U" if len(set(sums)) == 1 else SIDE[sums.index(min(sums))]


def source_counts(directory, early, k3, release):
    files = {r["path"]: r["sha256"] for r in rows(STUDY / "maundia/sources.tsv")}

    def content(path, digest):
        raw = path.read_bytes()
        check(sha256(raw).hexdigest() == digest, "changed tree or registration " + str(path))
        return raw

    gene_order = ["species"] + [r["gene"] for r in rows(STUDY / "maundia/loci.tsv")]
    check(len(gene_order) == 354 and len(set(gene_order)) == 354, "orders")
    index = {(r["release"], r["gene"]): r for r in rows(STUDY / "g36/originals.tsv")}
    current = {r["locus"]: r for r in rows(STUDY / "kew3/numeric/ledger.tsv")}
    queried = set(CODES.values())
    anchors = {
        r["identifier"]: int(r["left"])
        for r in rows(STUDY / "kew3_pair/audit.tsv.gz")
        if r["release"] == "4" and r["left"] and 37 <= int(r["left"]) <= 67
    }
    check(len(anchors) == 31, "missing G10 anchor")
    register = {}
    for v in ("1.1", "2.1", "3.0"):
        f = "k" + v + "-sequence_manifest.txt"
        content(directory / f, files[f])
        data = rows(directory / f)
        ids = [x["Sequence_ID"].strip() for x in data]
        chosen = {x for x in queried if x in ids}
        if v != "3.0":
            check(
                {anchors[k] for k in set(ids) & anchors.keys()}
                == ({41} if v == "1.1" else {41, *ORDER}),
                "direct coverage",
            )
        register[v] = {}
        for id_ in chosen:
            matches = [i for i, y in enumerate(ids, 1) if id_ in y.split("_")]
            check(
                len(matches) == 1 and ids[matches[0] - 1] == id_,
                "identifier appears twice or with others",
            )
            record = data[matches[0] - 1]
            check(
                (record["Repository_name"], record["Sequence_type"])
                == (("oneKP", "Transcript") if id_ == "BYQM" else ("INSDC", "Read")),
                "type",
            )
            register[v][id_] = matches[0]
    references = table(release, "occurrences")
    occurrence = {(r["release"], int(r["position"]), r["identifier"]): r for r in references}
    check(len(occurrence) == len(references), "duplicate leaf check")
    expected = table(release, "ledger")
    actual = []
    seen = Counter()
    for position, gene in enumerate(gene_order, -1):
        trees = {}
        for v in register:
            if v == "3.0":
                raw = content(k3 / current[gene]["source"], current[gene]["source_sha256"])
            elif position == -1:
                name = "k" + v + ".tree"
                raw = content(directory / name, files[name])
            elif (v, gene) in index:
                raw = content(early / (v + "-" + gene + ".tree"), index[v, gene]["sha256"])
            else:
                continue
            tips = paths(raw, queried)
            check(tips.keys() <= register[v].keys(), "unregistered raw label")
            trees[v] = tips
            seen[v] += 1
            for code in register[v]:
                entry = occurrence.pop((v, position, code))
                check(
                    entry["locus"] == gene
                    and entry["status"] == ("unique" if code in tips else "absent"),
                    "presence differs",
                )
                if v != "3.0" and code in tips:
                    check(
                        sha256(tips[code][1].encode()).hexdigest() == entry["leaf_sha256"],
                        "old label differs",
                    )
        for r in ORDER:
            item = dict(position=str(position), locus=gene, r=str(r), c="41")
            for col, version, first in zip(
                METHODS, ("1.1", "2.1", "3.0", "3.0"), "XXXS", strict=True
            ):
                item[col] = (
                    direction(trees[version], CODES[first], CODES[str(r)], CODES["Q"], CODES["C"])
                    if version in trees
                    else "."
                )
            actual.append(item)
        if (position + 1) % 100 == 0:
            print("direct", position + 1, flush=True)
    check(not occurrence and seen == {"1.1": 348, "2.1": 352, "3.0": 354}, "missing occurrence")
    check(expected == actual and len(actual) == 1416, "mismatch on raw, unpruned trees")
    print("Raw paths", sum(seen.values()), "occurrences", len(references), "rows", len(actual))
    return actual


def grade(series):
    n = len(series)
    votes = {}
    result = "mixed" if n > 1 else "single" if n else "missing"
    for letter in SIDE:
        vector = [Fraction(v.count(letter), len(v)) for v in series]
        values = [sum(vector[:i] + vector[i + 1 :]) / (n - 1) for i in range(n)] if n > 1 else []
        votes["mean_" + letter] = str(sum(vector) / n) if n else ""
        votes["min_" + letter] = str(min(values)) if n > 1 else ""
        if n > 1 and letter != "U" and all(2 * x > 1 for x in values):
            result = letter
    return result, votes


def decisions(data, results):
    contrasts, totals, main, details, transitions = (
        table(results, n) for n in ("contrasts", "joint", "grades", "details", "transitions")
    )

    def locate(group, keys):
        ref = {tuple(r[k] for k in keys): r for r in group}
        check(len(ref) == len(group), "duplicate control")
        return ref

    by_group = ("scope", "drop")
    a = locate(contrasts, by_group + ("part",))
    b = locate(totals, by_group + ("part", "word"))
    c = locate(main, by_group + ("column",))
    d = locate(details, by_group + ("column", "part"))
    e = locate(transitions, by_group + ("position", "word"))
    control = {
        "early": "0",
        "v2": "1",
        "v3": "2",
        "original": "3",
        "release": "12",
        "replace": "23",
        "endpoints": "13",
        "triple": "123",
    }
    for slot, ns in control.items():
        cols = [METHODS[int(j)] for j in ns]
        for drop in ("0", "48", "50", "51", "52", "41"):
            series = defaultdict(list)
            labels = {}
            for row in data:
                if drop in (row["r"], row["c"]):
                    continue
                point = "".join(row[k] for k in cols)
                if set(point) <= set(SIDE):
                    j = int(row["position"])
                    series[j].append(point)
                    labels[j] = row["locus"]
            for j, words in series.items():
                for word, n in Counter(words).items():
                    t = e.pop((slot, drop, str(j), word))
                    check(int(t["count"]) == n and t["locus"] == labels[j], "site transition")
            grouped = {}
            for part in ("species", "all", "even", "odd"):
                subset = [
                    x
                    for j, x in series.items()
                    if part == "species"
                    and j < 0
                    or j >= 0
                    and (part == "all" or part == ("even" if j % 2 == 0 else "odd"))
                ]
                grouped[part] = subset
                words = [u for x in subset for u in x]
                switch = [t for t in words if len(set(t)) > 1]
                twice = [t for t in switch if len(t) == 3 and t[0] != t[1] and t[1] != t[2]]
                expected = (
                    len(subset),
                    len(words),
                    len(switch),
                    sum("U" in t for t in switch),
                    len(twice),
                    sum(t[0] == t[2] for t in twice),
                )
                t = a.pop((slot, drop, part))
                check(
                    expected
                    == tuple(
                        int(t[k])
                        for k in (
                            "n",
                            "observed",
                            "different",
                            "mixed_with_U",
                            "changed_twice",
                            "cancel",
                        )
                    ),
                    "contrast",
                )
                for word in map("".join, product(SIDE, repeat=len(cols))):
                    check(
                        words.count(word) == int(b.pop((slot, drop, part, word))["count"]),
                        "transition cell",
                    )
            for i, col in enumerate(cols):
                item = c.pop((slot, drop, col))
                verdicts = []
                for part in ("all", "even", "odd"):
                    vector = ["".join(t[i] for t in array) for array in grouped[part]]
                    result, values = grade(vector)
                    t = d.pop((slot, drop, col, part))
                    check(
                        all(t[k] == v for k, v in values.items())
                        and t["vote"] == result
                        and int(t["n"]) == len(vector),
                        "mean or minimum",
                    )
                    check(
                        item[{"all": "vote"}.get(part, part)] == result
                        and int(item["n" if part == "all" else "n_" + part]) == len(vector),
                        "wrong half",
                    )
                    verdicts.append(result)
                best = verdicts[0] if len(set(verdicts)) == 1 and verdicts[0] in set("ABC") else ""
                check(
                    item["unanimous"] == best
                    and int(item["quartets"]) == sum(map(len, grouped["all"])),
                    "grade",
                )
    check(not any((a, b, c, d, e)), "extra records")
    print(
        "Combined grades",
        len(main),
        "fractions",
        len(details),
        "cells",
        len(totals),
        "transitions",
        len(transitions),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, required=True)
    parser.add_argument("--early", type=Path, required=True)
    parser.add_argument("--kew3", type=Path, required=True)
    parser.add_argument("--counts", type=Path, default=SOURCE)
    parser.add_argument("--results", type=Path, default=RESULTS)
    args = parser.parse_args()
    decisions(source_counts(args.records, args.early, args.kew3, args.counts), args.results)
