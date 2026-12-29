"""Check G68 minimality by explicit counterexamples and upward closure."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from study.g65.audit import UPPER, clades, generate, score, shown
from tibo.systematics import ensure, rows


def main():
    data = HERE / "results"
    rules = {r["id"]: (r["x"], r["y"], r["z"]) for r in rows(data / "rules.tsv")}
    listed = list(rows(data / "minimal.tsv"))
    flags = ("score_above_3", "always_admits_two", "same_seven")
    tests = {f: set() for f in flags}
    for row in listed:
        tests[row["test"]].add(sum(1 << (int(v[1:]) - 1) for v in row["rules"].split(",")))
    seven = {
        (int(r["score"]), r["optima"])
        for r in rows(HERE.parent / "g65/results/spectrum.tsv")
        if r["case"] == "p21" and int(r["local_pairs"])
    }
    # Collect masks admitting at least one counterexample in a concrete local tree.
    bad = {f: set() for f in flags}
    for t in generate(UPPER):
        sets = []
        clades(t, sets)
        m = sum(1 << i for i, r in enumerate(rules.values()) if shown(r, sets))
        for d in (1, 2, 3):
            (v, g), _ = score(t, d)
            if v + 1 == 3:
                bad[flags[0]].add(m)
            if 1 not in g:
                bad[flags[1]].add(m)
            if (v + 1, "|".join(f"0,{x + 1},{v - x}" for x in sorted(g))) not in seven:
                bad[flags[2]].add(m)
    for r in rows(data / "properties.tsv"):
        f = r["test"]
        forbidden = bad[f].copy()
        for i in range(len(rules)):
            forbidden.update({m & ~(1 << i) for m in forbidden})
        minimal = tests[f]
        good = minimal.copy()
        for i in range(len(rules)):
            good.update({m | (1 << i) for m in good})
        ensure(
            len(good) == int(r["sufficient"])
            and len(minimal) == int(r["minimal"])
            and len(good) + len(forbidden) == 65536
            and good.isdisjoint(forbidden)
            and all(x == y or x & y != x for x in minimal for y in minimal),
            "property mismatch",
        )
        print(f, len(minimal), len(good), len(forbidden))


if __name__ == "__main__":
    main()
