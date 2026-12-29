"""Independent G64 audit. Standard library only, no TIBO imports."""

import gzip
from collections import defaultdict
from csv import DictReader
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
HERE = ROOT / "study/g64"
OUT = HERE / "results"


def rows(path):
    with (gzip.open if path.suffix == ".gz" else open)(
        path, "rt", encoding="utf-8-sig"
    ) as f:
        yield from DictReader(f, delimiter="\t")


def fields(row, names):
    return tuple(row[k] for k in names.split())


def verdict(series):
    if len(series) < 2:
        return ("missing", "single")[len(series)], ""
    totals = list(map(sum, zip(*series)))
    # Explicitly test every possible withdrawal, even when a tie is possible.
    bounds = [
        min((z - s[i]) / (len(series) - 1) for s in series)
        for i, z in enumerate(totals)
    ]
    return next((c for c, v in zip("ABC", bounds) if v > Fraction(1, 2)), "mixed"), str(
        bounds[1]
    )


def main():
    assert __debug__, "requires python without -O"
    matrix = defaultdict(dict)
    ordinals = {}
    for r in rows(HERE / "counts/cells.tsv.gz"):
        pos = int(r["position"])
        assert ordinals.setdefault(pos, r["locus"]) == r["locus"]
        k = fields(r, "panel node block question record")
        assert pos not in matrix[k]
        a, b, c, u = map(int, fields(r, "xz xy yz u"))
        total = a + b + c + u
        matrix[k][pos] = tuple(Fraction(i, total) for i in (a, b, c)) if total else ()
    assert len(matrix) == 244 and all(
        set(v) == set(range(353)) for v in matrix.values()
    )
    trigger = {
        r["profile"]: fields(r, "node block action record")
        for r in rows(ROOT / "study/g41/constraints/triggers/profiles.tsv")
    }
    matches = 0
    for r in rows(ROOT / "study/g41/constraints/triggers/counts.tsv.gz"):
        n, b, a, m = trigger[r["profile"]]
        for p, pre in (("z24-loci", "old_"), ("z24-retained", "new_")):
            k = (p, n, b, "I" if a == "in" else "O", m)
            if k in matrix:
                counts = [int(r[pre + x]) for x in "ABCU"]
                total = sum(counts)
                old = tuple(Fraction(i, total) for i in counts[:3]) if total else ()
                assert matrix[k][int(r["position"])] == old
                matches += 1
    assert matches > 0
    supports = defaultdict(set)
    limits = {
        fields(r, "panel node block question record window half"): r["B_min"]
        for r in rows(OUT / "limits.tsv")
    }
    checked = set()
    for r in rows(OUT / "profiles.tsv"):
        p, n, b, q, m, w = fields(r, "panel node block question record window")
        k = (p, n, b, q, m)
        assert (k, w) not in checked
        checked.add((k, w))
        seq = []
        for i, s in matrix[k].items():
            t = matrix["z24-loci", n, b, q, m][i]
            if s:
                if w == "shares_only" and not t:
                    continue
                seq.append((i, t if t and w == "scope_only" else s))
        results = []
        for h in ("all", "0", "1"):
            vals = [v for i, v in seq if h == "all" or str(i % 2) == h]
            v, low = verdict(vals)
            results.extend([str(len(vals)), v])
            if (*k, w, h) in limits:
                assert limits.pop((*k, w, h)) == low
        assert tuple(results) == fields(r, "n vote n0 half0 n1 half1")
        fired = results[1] == results[3] == results[5] and results[1] in ("B", "C")
        assert int(r["fired"]) == int(fired)
        if fired:
            supports[p, n, b, w, q].add(m)
    assert len(checked) == 732 and not limits
    for r in rows(OUT / "variables.tsv"):
        k = fields(r, "panel node block window")
        i, o = supports[*k, "I"], supports[*k, "O"]
        assert int(r["dual"]) == int(bool(i and o))
        for name, records in zip(("include", "exclude", "shared"), (i, o, i & o)):
            assert r[name] == ",".join(sorted(records))
    graph = defaultdict(set)
    excluded = set()
    for r in rows(ROOT / "study/g61/results/sources.tsv.gz"):
        if r["window"] == "base_A" and int(r["flag"]):
            excluded.add(
                (
                    *fields(r, "panel node block"),
                    "in" if r["question"] == "I" else "out",
                )
            )
    original = {
        (*fields(r, "panel node block"), "in" if r["question"] == "I" else "out")
        for r in rows(ROOT / "study/g61/results/sources.tsv.gz")
        if r["window"] == "native" and int(r["flag"])
    }
    assert excluded <= original
    for r in rows(ROOT / "study/g44/results/edges.tsv.gz"):
        if fields(r, "layer scope") != ("working", "split"):
            continue
        p = r["panel"]
        e = (
            fields(r, "node block action"),
            fields(r, "other_node other_block other_action"),
        )
        if not any((p, *x) in original - excluded for x in e):
            graph[p].add(e)
    for r in rows(OUT / "edges.tsv.gz"):
        p = r["panel"]
        a, b = (
            fields(r, "node block action"),
            fields(r, "other_node other_block other_action"),
        )
        graph[p].remove((a, b))
        x, y = (
            supports[p, n, z, "native", "I" if act == "in" else "O"]
            for n, z, act in (a, b)
        )
        assert x & y and r["shared"] == ",".join(sorted(x & y))
    assert not any(graph.values())
    print(len(checked), "profiles;", matches, "legacy cells; residual edges agree")


if __name__ == "__main__":
    main()
