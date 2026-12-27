"""Pages projection for G24 and G25. No labels or local research files are needed."""

from collections import defaultdict
from pathlib import Path

ROOT = Path("study")
G25 = ROOT / "g25"
COLUMNS = (
    "usable",
    "xz",
    "xy",
    "yz",
    "unresolved",
    "min_xz",
    "min_xy",
    "min_yz",
    "vote",
    "half0",
    "half1",
    "n0",
    "n1",
)
CHOICES = ("base", "a", "b", "common", "fresh_a", "fresh_b")
CONTROLS = ("base_on_a", "base_on_b", "base_shared", "a_shared", "b_shared", "only_a", "only_b", "rest")


def panel(r):
    return [
        int(r[k])
        if k in ("usable", "n0", "n1")
        else r[k]
        if k in ("vote", "half0", "half1")
        else float(r[k])
        if r[k]
        else None
        for k in COLUMNS
    ]


def export(out, emit, table, require):
    def read(name, source=G25):
        return table(source / (name + ".tsv.gz"))

    branch = list(table(G25 / "branches.tsv"))
    require(len(branch) == 469, "missing branch summaries")
    policies = ("g24work", "g24strict", "g25work", "g25strict")
    stream = []
    layers = list(zip(read("results/decisions", ROOT / "g24"), read("results/decisions"), strict=True))
    for old, new in layers:
        require(old["id"] == new["id"] and old["node"] == new["node"], "tree order changed")
        stream.append([int(t[k]) for t in (old, new) for k in ("working", "strict")])
    sizes = dict(zip(policies, map(sum, zip(*stream, strict=True)), strict=True))
    require(list(sizes.values()) == [11805, 2800, 11782, 2794], "unfamiliar views")
    cases = {r["node"]: r for r in branch}
    for c in read("results/disputed"):
        s = cases[c["node"]]
        s.update({k: c[k] for k in ("g23", "g24", "support", "counter", "missing", "few", "mixed")})
    for c in table(ROOT / "g24/disputed.tsv"):
        cases[c["node"]]["kew"] = {
            k: c[k] for k in ("main", "rivals", "projected", "runs", "reason", "raw", "raw_mask")
        }
    emit(
        out,
        "atlas25",
        {
            "views": policies,
            "counts": sizes,
            "masks": "".join(format(sum(n << i for i, n in enumerate(a)), "x") for a in stream),
            "branches": branch,
        },
    )

    # Compact, lossless: the same set or the same vector may recur in many tests.
    ordinals = {}
    sets = []

    def store(s):
        if s not in ordinals:
            ordinals[s] = len(sets)
            sets.append([int(v) for v in s.split(",") if v])
        return ordinals[s]

    universes = defaultdict(list)
    for r in read("inputs/matching"):
        universes[r["peer"] + "-" + r["policy"]].append(int(r["left"]))
    values = {}
    scores = []

    def save(r):
        result = tuple(panel(r))
        if result not in values:
            values[result] = len(scores)
            scores.append(result)
        return values[result]

    raw = defaultdict(list)
    for r in read("results/evidence"):
        raw[r["test"]].append((r["side"], save(r)))
    lookup = {}
    tests = []
    arms = {}
    for row, r in zip(read("inputs/comparisons"), read("inputs/matrix"), strict=True):
        code = r["test"]
        require(code == row["test"] and code not in lookup, "wrong problem")
        votes = raw.pop(code)
        require(
            [s for s, _ in votes] == (["left"] if row["peer"] == "kew4" else ["left", "right"]),
            "panel order",
        )
        lookup[code] = len(tests)
        arms[code] = tuple(store(r[k]) for k in "xzy")
        tests.append([code, int(row["d"]), *[v for _, v in votes]])
        # D uses positive include indices or the bitwise inverse for excludes.
        d = store(r["d"])
        tests[-1].insert(2, d if r["mode"] == "include" else ~d)
    ctrl = defaultdict(lambda: defaultdict(list))
    for r in read("results/controls"):
        ctrl[r["context"]][r["view"]].append(save(r))
    comparisons = defaultdict(list)
    for r, d in zip(read("inputs/contexts"), read("results/contexts"), strict=True):
        node = r["node"]
        require(all(r[k] == d[k] for k in ("origin", "node", "branch", "test")), "scope alignment")
        ctx = {
            k: r[k]
            for k in (
                "origin",
                "peer",
                "policy",
                "test",
                "branch",
                "projected",
                "ancestor_a",
                "ancestor_b",
                "shape",
            )
        }
        v = ctrl[d["context"]]
        require(len({arms[r[k]] for k in CHOICES}) == 1 and set(v) == set(CONTROLS), "bad grouping")
        ctx.update({k: lookup[r[k]] for k in CHOICES})
        ctx.update({k: d[k] for k in ("context", "main", "first", "second", "fresh", "common_loci")})
        ctx["arms"] = arms[r["base"]]
        ctx["results"] = {k: d[k] for k in (*CHOICES, *CONTROLS)}
        ctx["controls"] = [v[k] for k in CONTROLS]
        comparisons[node].append(ctx)
    require(not raw and len(lookup) == 9294 and len(ctrl) == 3321, "unaccounted panels")
    require(all(len(comparisons[k]) == int(r["contexts"]) for k, r in cases.items()), "case coverage")
    emit(
        out,
        "review",
        {
            "columns": COLUMNS,
            "controls": CONTROLS,
            "scores": scores,
            "tests": tests,
            "comparisons": comparisons,
        },
    )
    emit(out, "regions", {"sets": sets, "universes": universes})
