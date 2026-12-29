"""G59. Separate across-version and within-tree contrasts on identical observed quartets."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .early_kew import GENES
from .historical_counts import COUNTS, KEYS
from .historical_sources import ALT, EXTRA, HOME, VERSION, C, E, M, P, R, Z
from .optional_scores import HALVES, classify
from .systematics import dump, ensure, rows, tsv

RESULTS = HOME / "results"
AXES = {
    "early": ("x1",),
    "v2": ("x2",),
    "v3": ("x3",),
    "original": ("s3",),
    "release": ("x2", "x3"),
    "replace": ("x3", "s3"),
    "endpoints": ("x2", "s3"),
    "triple": ("x2", "x3", "s3"),
}
DIRECTIONS = "ABCU"
EXCLUDE = (0, *R, C)


def breakdown(values):
    """A changed code may include an unresolved star, which stays in the denominator."""
    result = dict(
        observed=sum(values.values()), different=0, mixed_with_U=0, changed_twice=0, cancel=0
    )
    for code, n in values.items():
        if len(set(code)) == 1:
            continue
        result["different"] += n
        if "U" in code:
            result["mixed_with_U"] += n
        if len(code) == 3 and code[0] != code[1] != code[2]:
            result["changed_twice"] += n
            result["cancel"] += n * int(code[0] == code[-1])
    return result


def check(data, occurrences):
    seen = set()
    for row in data:
        j, r, c = map(int, (row["position"], row["r"], row["c"]))
        ensure(
            (j, r) not in seen
            and r in R
            and c == C
            and -1 <= j < 353
            and row["locus"] == (GENES[j] if j >= 0 else "species"),
            "different locus",
        )
        seen.add((j, r))
        for name, v, first in zip(
            KEYS, ("1.1", "2.1", "3.0", "3.0"), (EXTRA, EXTRA, EXTRA, M), strict=True
        ):
            value = row[name]
            present = occurrences.get((v, j))
            if present is None:
                ensure(value == ".", "no original file")
            elif {r, c, E, first} <= present:
                ensure(value in set(DIRECTIONS), "lost observed result")
            else:
                ensure(value == "-", "inferred vote without observation")
    ensure(len(seen) == 354 * 4, "missing raw case")


def domain(ledger, scope, drop):
    axes = AXES[scope]
    out = defaultdict(Counter)
    for r in ledger:
        if drop in (int(r["r"]), int(r["c"])):
            continue
        if all(r[a] in set(DIRECTIONS) for a in axes):
            out[int(r["position"])]["".join(r[a] for a in axes)] += 1
    return out


def grade(entries):
    """Exact means and exact minimum after every single-locus omission."""
    result, legacy = classify(entries)
    details = []
    for j, label in enumerate(HALVES):
        chosen = [x for x in entries if not j or x[0] % 2 == j - 1]
        n = len(chosen)
        facts = dict(part=label, n=n, vote=legacy[j]["vote"])
        for i, d in enumerate(DIRECTIONS):
            values = [Fraction(v[i], sum(v)) for k, g, v in chosen]
            facts["mean_" + d] = str(sum(values) / n) if n else ""
            facts["min_" + d] = str((sum(values) - max(values)) / (n - 1)) if n > 1 else ""
        details.append(facts)
    return result, details


def marginal(data, k):
    return tuple(sum(n for word, n in data.items() if word[k] == s) for s in DIRECTIONS)


def summarize(ledger):
    out = defaultdict(list)
    for drop in EXCLUDE:
        by_scope = {s: domain(ledger, s, drop) for s in AXES}
        for j, words in by_scope["triple"].items():
            for sub, offset in (("release", (0, 1)), ("replace", (1, 2)), ("endpoints", (0, 2))):
                c = Counter()
                for w, n in words.items():
                    c[w[offset[0]] + w[offset[1]]] += n
                ensure(c <= by_scope[sub][j], "triple not contained in paired comparison")
        for scope, axes in AXES.items():
            store = by_scope[scope]
            header = dict(scope=scope, drop=drop)
            for j, entries in sorted(store.items()):
                for word, n in sorted(entries.items()):
                    out["transitions"].append(
                        dict(
                            **header,
                            position=j,
                            locus="species" if j == -1 else GENES[j],
                            word=word,
                            count=n,
                        )
                    )
            for partition in ("species", "all", "even", "odd"):
                valid = [
                    (j, v)
                    for j, v in store.items()
                    if (
                        j == -1
                        if partition == "species"
                        else j >= 0 and (partition == "all" or j % 2 == int(partition == "odd"))
                    )
                ]
                combined = Counter()
                for j, v in valid:
                    combined.update(v)
                attrs = dict(**header, part=partition)
                out["contrasts"].append(dict(**attrs, n=len(valid), **breakdown(combined)))
                for t in product(DIRECTIONS, repeat=len(axes)):
                    word = "".join(t)
                    out["joint"].append(dict(**attrs, word=word, count=combined[word]))
            for i, name in enumerate(axes):
                entries = [
                    (j, GENES[j], marginal(d, i)) for j, d in sorted(store.items()) if j >= 0
                ]
                ensure(all(0 < sum(v) <= len(R) for j, g, v in entries), "invalid per-gene total")
                result, details = grade(entries)
                out["grades.tsv"].append(
                    dict(
                        **header, column=name, quartets=sum(sum(x) for j, g, x in entries), **result
                    )
                )
                out["details"].extend(dict(**header, column=name, **d) for d in details)
    return out


def calculate(counts=COUNTS):
    ledger = list(rows(source(counts, "ledger.tsv.gz")))
    seen = defaultdict(set)
    for r in rows(source(counts, "occurrences.tsv.gz")):
        k = r["release"], int(r["position"])
        seen[k]
        if r["status"] == "unique":
            seen[k].update((r["identifier"], int(r["tip"])))
    ensure(len(seen) == 1054, "missing published tree")
    check(ledger, seen)
    out = summarize(ledger)
    scope = list(rows(source(counts, "scope.tsv.gz")))
    for version in ("1.1", "2.1"):
        here = [r for r in scope if r["release"] == version]
        original = {int(r["left"]) for r in here if r["left"] and r["match"] == "run"}
        ensure(
            not original & set(range(54, 68))
            and not any(int(r["corrected"]) for r in here if r["match"] in ("run", "code")),
            "basis of empty side changed",
        )
        for j in range(-1, len(GENES)):
            if (version, j) not in seen:
                continue
            items = seen[version, j]
            out["arm_check"].append(
                dict(
                    release=version,
                    position=j,
                    locus="species" if j < 0 else GENES[j],
                    M=int(M in items),
                    other_M=int(EXTRA in items),
                    BYQM=int(E in items),
                    P=int(P in items),
                    other_P=int(ALT in items),
                    Z=int(Z in items),
                    C37_42=len(items & set(range(37, 43))),
                    R44_67=len(items & set(range(44, 68))),
                    C44_53=len(items & set(range(44, 54))),
                    L54_58=len(items & set(range(54, 59))),
                    R59_67=len(items & set(range(59, 68))),
                )
            )
    note = {
        "version": VERSION,
        "rows": {k: len(v) for k, v in out.items()},
        "axes": AXES,
        "withdrawals": EXCLUDE,
        "unchanged_without_corrections": True,
    }
    return {(k if k.endswith(".tsv") else k + ".tsv.gz"): tsv(v) for k, v in out.items()} | {
        "summary.json": dump(note)
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNTS)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or RESULTS, calculate(a.counts), not a.out))
