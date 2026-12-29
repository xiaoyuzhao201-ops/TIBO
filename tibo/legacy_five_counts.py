"""G82. Three dependent quartet questions on the same induced five-leaf tree."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from study.g73.independent.trees import arms, classify, index

from .benchmark import deliver
from .early_decisions import source
from .early_kew import originals
from .legacy_distance_counts import HOME as LAYERS
from .legacy_distance_counts import PANELS, STUDY
from .legacy_outer import KEY
from .published_panels import numerical
from .systematics import ensure, rows, tsv

BASE = STUDY / "g70"
HOME = STUDY / "g82"
VERSION = "g20261229.82"


def possibilities():
    leaves = "LRecd"
    edges = ["".join(edge) for edge in combinations(leaves, 2)]
    trees = (
        [()]
        + [(p,) for p in edges]
        + [(a, b) for a, b in combinations(edges, 2) if set(a).isdisjoint(b)]
    )
    for tree in trees:
        code = ""
        for partners in ("cLR", "Lcd", "Rcd"):
            answers = set()
            for pair in tree:
                if not set(pair) <= set("e" + partners):
                    continue
                mate = set(pair) - {"e"} if "e" in pair else set(partners) - set(pair)
                (leaf,) = mate
                answers.add("ABC"[partners.index(leaf)])
            code += answers.pop() if answers else "U"
            assert not answers
        yield {"cherries": ",".join(tree), "triple": code}


def key(r):
    return tuple(r[k] for k in KEY) + (r["position"],)


def tally(tree, e, l, r, c, out, expected):
    (call,) = [
        letter
        for letter, bits in zip("BACU", classify(tree, e, l, c, 1 << r), strict=True)
        if bits
    ]
    ensure(call == expected, "G70 direction")
    left = classify(tree, e, l, c, out)
    right = classify(tree, e, r, c, out)
    return {
        call + "ABCU"[j] + "ABCU"[k]: x & y
        for j, x in enumerate(left)
        for k, y in enumerate(right)
        if x & y
    }


def replay(directory, trees):
    theoretical = list(possibilities())
    allowed = {r["triple"] for r in theoretical}
    markers = defaultdict(lambda: defaultdict(list))
    for r in rows(source(BASE / "results", "pairs.tsv.gz")):
        markers[int(r["position"])][key(r)].append(r)
    queries = {
        (r["node"], r["record"], r["R"]): r
        for r in rows(source(BASE / "counts", "coverage.tsv"))
        if not r["missing"]
    }
    old_counts = {
        key(r): r["counts"].split(";")
        for r in rows(source(LAYERS / "counts", "observed.tsv.gz"))
        if key(r) in markers[int(r["position"])]
    }
    groups = defaultdict(list)
    for r in rows(source(LAYERS / "counts", "layers.tsv")):
        if r["version"] == "2.1":
            groups[r["node"]].append(
                sum(1 << int(t) for t in r["tips"].split(",") if t)
            )
    ids, active = arms("2.1")
    files = originals()
    zs = {p: iter(numerical(trees, p)) for p in PANELS}
    result = []
    for i in range(353):
        if i % 50 == 0:
            print(i, flush=True)
        current = {}
        batch = markers.pop(i, {})
        for p, it in zs.items():
            locus, raw = next(it)
            if batch:
                current[p] = index(raw, None)
        if not batch:
            continue
        raw = (directory / f"2.1-{locus}.tree").read_bytes()
        ensure(sha256(raw).hexdigest() == files["2.1", locus]["sha256"], "Kew hash")
        old = index(raw, ids, True)
        for k, records in batch.items():
            v, p, n, _block, record, _ = k
            new = current[p]
            common = old[0][0] & new[0][0]
            original = old_counts.pop(k)
            counts = [[0] * 16 for _ in original]
            seen = set()
            for pair in records:
                q = queries[n, record, pair["R"]]
                l, r, e, c = (int(q[j]) for j in "LReC")
                inside, sister, exterior = active[n, e]
                out = common & exterior
                ensure(
                    locus == pair["locus"]
                    and v == "2.1"
                    and out
                    and {l, r} <= inside
                    and sister == {c}
                    and all(common & (1 << u) for u in (l, r, e, c)),
                    "changed leaves",
                )
                a = tally(old, e, l, r, c, out, pair["Kew"])
                b = tally(new, e, l, r, c, out, pair["Z24"])
                ensure(
                    a.keys() <= allowed and b.keys() <= allowed,
                    "incompatible five-leaf votes",
                )
                bins = [[] for _ in original]
                for x, u in a.items():
                    for y, w in b.items():
                        union = u & w
                        if not union:
                            continue
                        for mask, entries, check in zip(
                            groups[n], bins, counts, strict=True
                        ):
                            amount = (union & mask).bit_count()
                            if not amount:
                                continue
                            entries.append(f"{x}{y}={amount}")
                            for side, t in enumerate((l, r), 1):
                                if t not in seen:
                                    check[
                                        4 * "ABCU".index(x[side])
                                        + "ABCU".index(y[side])
                                    ] += amount
                seen.update((l, r))
                result.append(
                    pair
                    | {
                        "L": l,
                        "e": e,
                        "C": c,
                        "counts": ";".join(
                            ",".join(sorted(cell)) or "-" for cell in bins
                        ),
                    }
                )
            ensure(
                seen == {u for u in inside if common & (1 << u)},
                "unmatched inner leaves",
            )
            for check, want in zip(counts, original, strict=True):
                ensure(
                    (",".join(map(str, check)) if any(check) else "-") == want,
                    "G76 layer mismatch",
                )
    ensure(
        not markers
        and not old_counts
        and all(next(it, None) is None for it in zs.values()),
        "unvisited inputs",
    )
    return {"trees.tsv": tsv(theoretical), "observed": result}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", type=Path, required=True)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(
        deliver(a.out or HOME / "counts", replay(a.originals, a.trees), a.out is None)
    )
