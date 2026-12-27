"""Check controls against independent all18 counts and summarise the transitions."""

import argparse
import csv
import gzip
import hashlib
from collections import Counter
from pathlib import Path


def check(value, message):
    if not value:
        raise ValueError(message)


def read(folder, manifest, key):
    path = folder / ("-".join(key) + ".tsv.gz")
    raw = gzip.decompress(path.read_bytes())
    check(hashlib.sha256(raw).hexdigest() == manifest[key]["sha256"], key)
    data = {}
    for row in csv.DictReader(raw.decode("ascii").splitlines(), delimiter="\t"):
        target = row["target"]
        check(target not in data, ("duplicate", target))
        n = int(row["ways"])
        shown = int(row["shown"])
        lo, hi = row["low"], row["high"]
        state = row["status"]
        check(
            0 <= shown <= n
            and bool(lo) == bool(hi) == bool(n)
            and (lo == hi) == (n <= 1)
            and state == ("none" if n == 0 else "one" if n == 1 else "many"),
            target,
        )
        data[target] = row["node"], state, n, lo, hi, shown
    check(
        len(data) == int(manifest[key]["targets"]) and list(data) == sorted(data),
        "coverage",
    )
    return data


def nested(small, large, compare_shown):
    check(small.keys() <= large.keys(), "target inclusion")
    for k, v in small.items():
        w = large[k]
        check(
            v[0] == w[0] and v[2] <= w[2] and (v[2] != w[2] or v[3:5] == w[3:5]),
            ("weaker condition lost solutions", k, v, w),
        )
        check(not compare_shown or v[5] <= w[5], ("shown relation", k))


def run(folder):
    with (folder / "canonical.tsv").open(encoding="ascii") as f:
        manifest = {
            (row["scope"], row["condition"], row["level"]): row
            for row in csv.DictReader(f, delimiter="\t")
        }
    check(len(manifest) == 144, "run common.py --all first")
    main = {
        (condition, t): read(folder, manifest, ("all18", condition, t))
        for condition in ("2", "1")
        for t in ["working", "strict"]
    }
    with (folder / "cross_level.tsv").open("w", encoding="ascii", newline="") as out:
        emit = csv.writer(out, delimiter="\t", lineterminator="\n").writerow
        emit(["condition", "working", "strict", "targets", "same_ways", "same_extrema"])
        for c in ("2", "1"):
            w, s = main[c, "working"], main[c, "strict"]
            check(s.keys() <= w.keys(), "target hierarchy")
            table = Counter()
            exact = Counter()
            equal = Counter()
            for k, y in s.items():
                x = w[k]
                pair = x[1], y[1]
                table[pair] += 1
                exact[pair] += y[2] == x[2]
                equal[pair] += bool(y[2]) and x[3:5] == y[3:5]
            for p in sorted(table):
                emit([c, *p, table[p], exact[p], equal[p]])
    with (
        (folder / "rescued.tsv").open("w", encoding="ascii", newline="") as out,
        (folder / "contrasts.tsv").open("w", encoding="ascii", newline="") as report,
    ):
        emit = csv.writer(out, delimiter="\t", lineterminator="\n").writerow
        summary = csv.writer(report, delimiter="\t", lineterminator="\n").writerow
        emit(
            [
                "level",
                "condition",
                "removed",
                "target",
                "node",
                "status",
                "ways",
                "low",
                "high",
                "shown",
            ]
        )
        summary(
            [
                "level",
                "condition",
                "scope",
                "changed_status",
                "more_ways",
                "restored",
                "one_to_many",
                "changed_shown",
            ]
        )
        for scope in sorted({k[0] for k in manifest}):
            issue = {}
            for c in ("2", "1"):
                for t in ["working", "strict"]:
                    rows = read(folder, manifest, (scope, c, t))
                    primary = main[c, t]
                    check(rows.keys() == primary.keys(), "targets")
                    nested(primary, rows, False)
                    issue[c, t] = rows
                    restored = changed = added = relax = shown = 0
                    for k, r in rows.items():
                        old = primary[k]
                        if r[2] and not old[2]:
                            restored += 1
                            if scope.startswith("omit_"):
                                emit([t, c, scope[5:], k, *r])
                        changed += old[1] != r[1]
                        added += old[2] != r[2]
                        relax += old[1] == "one" and r[1] == "many"
                        shown += old[5] != r[5]
                    summary([t, c, scope, changed, added, restored, relax, shown])
                    if scope.endswith("_both"):
                        nested(rows, read(folder, manifest, (scope[:-5], c, t)), True)
                restrained, loose = (
                    ("working", "strict") if c == "2" else ("strict", "working")
                )
                nested(
                    {k: issue[c, restrained][k] for k in issue[c, "strict"]},
                    issue[c, loose],
                    True,
                )
            for t in ("working", "strict"):
                nested(issue["1", t], issue["2", t], True)
    print("Verified", len(manifest), "canonical tables")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    run(args.folder)
