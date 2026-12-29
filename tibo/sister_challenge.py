"""G53. Score the registered four-way comparisons and query their original marker counts."""

import argparse
import gzip
import json
from collections import Counter
from hashlib import sha256
from itertools import groupby
from math import prod
from pathlib import Path

from .benchmark import deliver
from .optional_scores import HALVES, classify
from .sister_challenge_counts import COUNTS, HOME, KEY, VERSION, tests
from .systematics import dump, ensure, rows

RESULTS = HOME / "results"
PRIMARY = ("z24-loci", "unit", "all", "C")


def ledger():
    path = COUNTS / "ledger.tsv.gz"
    manifest = json.loads((COUNTS / "manifest.json").read_text())
    ensure(
        sha256(gzip.decompress(path.read_bytes())).hexdigest() == manifest[path.name]["sha256"],
        "integer digest",
    )
    groups = groupby(rows(path), lambda r: tuple(r[k] for k in KEY))
    for expected, (key, group) in zip(tests(), groups, strict=True):
        versions = list(group)
        ensure(expected == key and len(versions) == 353, "comparison scope")
        yield key, versions


def analyze(group):
    entries = []
    unmeasured = Counter()
    for j, r in enumerate(group):
        dims = tuple(int(r["n" + k]) for k in "xyzw")
        votes = tuple(int(r[k]) for k in "ABCU")
        ensure(j == int(r["position"]) and sum(votes) == prod(dims), "marker extent")
        if sum(votes):
            entries.append((j, r["locus"], votes))
        else:
            unmeasured.update(k for k, n in zip("xyzw", dims, strict=True) if not n)
    grade, parts = classify(entries)
    grade.update({"absent_" + k: unmeasured[k] for k in "xyzw"})
    grade["unresolved_only"] = sum(not sum(v[:3]) for _, _, v in entries)
    return grade, parts


def score(out=None):
    grades = []
    details = []
    for key, group in ledger():
        main, parts = analyze(group)
        ids = dict(zip(KEY, key, strict=True))
        grades.append({**ids, **main})
        for name, part in zip(HALVES, parts, strict=True):
            details.append({**ids, "subset": name, **part})
    ensure(len(grades) == 180 and len(details) == 540, "summary extent")
    totals = Counter(r["unanimous"] or "unassigned" for r in grades)
    return deliver(
        out or RESULTS,
        {
            "grades": grades,
            "details": details,
            "summary.json": dump(
                {"version": VERSION, "tests": len(grades), "classifications": dict(totals)}
            ),
        },
        out is None,
    )


def query(key, position):
    ensure(key in set(tests()), "unregistered scope")
    for k, group in ledger():
        if k == key:
            grade, parts = analyze(group)
            summary = {
                "key": dict(zip(KEY, key, strict=True)),
                "grade": grade,
                "scores": dict(zip(HALVES, parts, strict=True)),
            }
            if position is not None:
                ensure(0 <= position < len(group), "marker position")
                summary["marker"] = group[position]
            return summary
    raise ValueError("missing trial")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--query", nargs=4, metavar=("PANEL", "SCOPE", "Y", "W"))
    parser.add_argument("--position", type=int)
    a = parser.parse_args()
    if a.query:
        ensure(not a.out, "query does not generate scores")
        print(dump(query(tuple(a.query), a.position)), end="")
    else:
        ensure(a.position is None, "position needs query")
        print(score(a.out))
