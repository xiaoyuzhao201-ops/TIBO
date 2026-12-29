"""G95 independent count using full-tree path distances for linked L and e substitutions."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
sys.path.insert(0, str(STUDY.parent))
from study.g43.independent.check import index
from study.g58.independent.byqm import classify, identity
from study.g58.independent.check import bridge, ensure, original, release_rows, rows


def paths(raw):
    parents, _, tips = index(raw, ())

    @lru_cache(None)
    def path(leaf):
        node = tips[leaf]
        result = {}
        while node >= 0:
            result[node] = len(result)
            node = parents[node]
        return result

    @lru_cache(None)
    def distance(x, y):
        return next(j + path(x)[v] for v, j in path(y).items() if v in path(x))

    return set(tips), distance


def verify():
    base, R, C, L, other = identity()
    links = original()[1]
    old = {v: k for k, v in bridge()[0].items()}
    table = {int(r["k3"]): r for r in rows(HERE / "results/references.tsv")}
    for t in R | C | {L}:
        k = old[t]
        ensure(
            int(table[t]["z24"]) == links["literal"][k]
            and table[t]["chen"] == str(links["chen"].get(k, "")),
            "G27 references",
        )
    restricted = [{t for t in group if old[t] not in links["chen"]} for group in (R, C)]
    (alt,) = [t for t, r in table.items() if r["source"] == "ERR4179985"]
    modes = ["base", "change_L", "change_e", "both"]
    ledger = {
        (r["batch"], int(r["position"]), r["mode"]): r for r in rows(HERE / "results/ledger.tsv")
    }
    patterns = {
        (r["batch"], int(r["position"]), r["pattern"]): int(r["count"])
        for r in rows(HERE / "results/patterns.tsv")
    }
    graded = defaultdict(list)
    old_table = {int(r["position"]): r for r in rows(STUDY / "g58/byqm/ledger.tsv.gz")}
    for pos, gene, raw in release_rows(STUDY / "kew3/numeric"):
        ordinal = pos - 1
        tips, dist = paths(raw)
        for batch, (r, c) in [("full", (R, C)), ("without_chen_links", restricted)]:
            counts = Counter()
            variants = Counter()
            for a, b in product(r & tips, c & tips):
                group = ""
                for i, (e, l) in enumerate(product((base, alt), (L, other))):
                    if e in tips and l in tips:
                        k = classify(l, a, e, b, dist)
                        counts[i, k] += 1
                        group += k
                if len(group) == 4:
                    variants[group] += 1
            for key, n in variants.items():
                ensure(n == patterns.pop((batch, ordinal, key)), "joint pattern")
            for i, mode in enumerate(modes):
                row = ledger.pop((batch, ordinal, mode))
                votes = [counts[i, k] for k in "ABCU"]
                ensure(
                    row["locus"] == gene
                    and votes == [int(row[k]) for k in "ABCU"]
                    and int(row["joint"]) == bool(variants),
                    "locus",
                )
                if batch == "full" and i < 2:
                    ensure(
                        votes
                        == [int(old_table[ordinal][k]) for k in ("ABCU" if i == 0 else "abcu")],
                        "old G58",
                    )
                if pos and sum(votes):
                    for scope in ["own", "joint"] if variants else ["own"]:
                        for half in ("all", "even" if ordinal % 2 == 0 else "odd"):
                            graded[batch, mode, scope, half].append(
                                [Fraction(x, sum(votes)) for x in votes]
                            )
    ensure(not ledger and not patterns, "extra rows")
    for row in rows(HERE / "results/details.tsv"):
        cells = graded.pop(tuple(row[k] for k in ("batch", "mode", "scope", "half")))
        ensure(len(cells) == int(row["n"]), "locus count")
        for k, v in zip("ABCU", zip(*cells, strict=True), strict=True):
            ensure(float(row["mean_" + k]) == float(format(float(sum(v) / len(v)), ".15g")), "mean")
            if k != "U":
                low = min((sum(v) - u) / (len(v) - 1) for u in v)
                ensure(
                    float(row["min_" + k]) == float(format(float(low), ".15g"))
                    and (low > Fraction(1, 2)) == (k == row["vote"]),
                    "leave one out",
                )
    ensure(not graded, "grade coverage")
    print("G95 full-tree distances, patterns, G58 and jackknife verified")


if __name__ == "__main__":
    verify()
