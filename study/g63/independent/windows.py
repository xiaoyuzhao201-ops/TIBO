"""Compare the G63 45 near-arm choices to raw joint cells and LCM votes from scratch."""

import argparse
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from study.g63.independent.check import COUNT, INNER, SISTER, V, check, index, table
from study.g63.independent.scores import grade

WINDOWS = HERE.parent / "windows"


def verify(counts, windows):
    key = "policy a c tree "
    steps = index(windows, "steps", key + "step")
    effects = index(windows, "effects", key + "part direction")
    sites = index(windows, "loci", key + "position")
    n = len(steps), len(effects), len(sites)
    raw = defaultdict(lambda: defaultdict(dict))
    for r in table(counts, "joint"):
        a, c = int(r["a"]), int(r["c"])
        if a not in INNER:
            continue
        for h, t in enumerate(("kew", "z24")):
            raw[r["policy"], t][int(r["position"])][a, c] = tuple(
                sum(int(r[v + w if h == 0 else w + v]) for w in V) for v in V
            )

    def labels(s):
        return ",".join(map(str, sorted(s)))

    def votes(records):
        return tuple(map(sum, zip(*records, strict=True)))

    for (p, tree), grid in raw.items():
        before = {j: votes(pairs.values()) for j, pairs in grid.items()}
        for bits in product([0, 1], repeat=6):
            chosen = {u for u, v in zip(sorted(INNER | SISTER), bits, strict=True) if v}
            if not chosen & INNER or not chosen & SISTER:
                continue
            head = p, labels(chosen & INNER), labels(chosen & SISTER), tree
            changed = {}
            for j, lookup in grid.items():
                keep = [v for k, v in lookup.items() if set(k) <= chosen]
                old = before[j]
                new = votes(keep)
                if keep:
                    changed[j] = new
                row = sites.pop((*head, str(j)))
                check(
                    int(row["kept"]) == int(bool(new))
                    and int(row["n"]) == sum(old)
                    and row["after_n"] == (str(sum(new)) if new else ""),
                    "lost site",
                )
                for i, code in enumerate(V):
                    check(
                        int(row["before_" + code]) == old[i]
                        and row["after_" + code] == (str(new[i]) if new else ""),
                        "site totals",
                    )
                    delta = (
                        str(Fraction(new[i], sum(new)) - Fraction(old[i], sum(old))) if new else ""
                    )
                    check(row["change_" + code] == delta, "site delta")
            labels3 = "before", "common", "after"
            recovered = {}
            for stage, scores in zip(
                labels3, (before, {j: before[j] for j in changed}, changed), strict=True
            ):
                row = steps.pop((*head, stage))
                signals = []
                for q, part in enumerate(("all", "even", "odd")):
                    v = [vals for j, vals in scores.items() if not q or j % 2 == q - 1]
                    w, z = grade(v)
                    check(
                        row["vote" if not q else part] == w
                        and int(row["n" if not q else "n_" + part]) == len(v),
                        "mean vote",
                    )
                    signals.append(w)
                    recovered[stage, part] = len(v), w, z
                stable = signals[0] if len(set(signals)) == 1 and signals[0] in tuple("ABC") else ""
                check(row["unanimous"] == stable, "bad stable vote")
            for part, d in product(("all", "even", "odd"), V):
                row = effects.pop((*head, part, d))
                for field in ("mean", "min"):
                    z = []
                    for stage in labels3:
                        nn, w, actual = recovered[stage, part]
                        f = actual[field + "_" + d]
                        check(
                            row[stage + "_" + field] == f
                            and row[stage + "_vote"] == w
                            and int(row["n" if stage == "before" else "kept"]) == nn,
                            "bad loss stage",
                        )
                        z.append(f)
                    if all(z):
                        a, b, c = map(Fraction, z)
                        expected = (
                            str(b - a),
                            str(c - b),
                            str(c - a),
                            str(int((b - a) * (c - b) < 0)),
                        )
                    else:
                        expected = "", "", "", "0"
                    check(
                        tuple(row[k + "_" + field] for k in ("lost", "weight", "total", "oppose"))
                        == expected,
                        "wrong difference",
                    )
    check(not (steps or effects or sites), "extra supplied row")
    print("Verified all near-arm choices, exact effects and locus terms", n)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts", type=Path, default=COUNT)
    cli.add_argument("--windows", type=Path, default=WINDOWS)
    a = cli.parse_args()
    verify(a.counts, a.windows)
