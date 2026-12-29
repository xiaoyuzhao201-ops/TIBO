"""G63. Trace a shared quartet back to each observed outer tip, with its two calls."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_kew import GENES, originals
from .eminium_comparison import load
from .eminium_old import (
    COLORS,
    COUNT,
    HOME,
    JOINT,
    VERSION,
    E,
    T,
    X,
    Y,
    mapping,
    masks,
    old_tree,
)
from .published_panels import numerical
from .quartet_rows import integers, leaves
from .systematics import dump, ensure

OUTSIDE = HOME / "outside"


def split(d, views):
    """Partition D by its whole string of ABCU pairs in A-major order."""
    buckets = {"": sum(1 << i for i in d)}
    for view in views:
        expanded = {}
        for label, here in buckets.items():
            for color, side in zip(COLORS, view, strict=True):
                if cut := here & side:
                    expanded[label + color] = cut
        buckets = expanded
    ensure(sum(b.bit_count() for b in buckets.values()) == len(d), "lost outer tips")
    return {p: [i for i in sorted(d) if b >> i & 1] for p, b in sorted(buckets.items())}


def project(coverage, series, registered, corrected, k, z, j):
    available = leaves(k) & leaves(z)
    x, c, d = available & X, available & Y, available & (registered - X - Y)
    ensure(E in available and x and c and d and T not in d, "not a measured quartet")
    calls = [masks(tree, x, c, d) for tree in (k, z)]
    keys = list(product(sorted(x), sorted(c)))
    classes = split(d, [row[pair] for pair in keys for row in calls])
    for mode, absent in (("all", set()), ("omit", corrected)):
        tag = mode, "paired", j
        record = coverage[tag]
        active = d - absent
        bits = sum(1 << i for i in active)
        ensure(
            int(record["d"]) == len(active)
            and sha256(bits.to_bytes(2560, "little").hex().encode()).hexdigest()
            == record["outside_sha256"]
            and set(keys) == {p for p in series[tag] if p[0] != T},
            "changed paired exterior membership",
        )
        for i, pair in enumerate(keys):
            totals = Counter()
            for word, group in classes.items():
                totals[word[2 * i : 2 * i + 2]] += len(set(group) - absent)
            ensure(
                tuple(totals[v] for v in JOINT) == series[tag][pair],
                "different G63 joint marginals",
            )
    for word, group in classes.items():
        yield dict(
            position=j,
            locus=GENES[j],
            pairs=",".join(f"{a}/{b}" for a, b in keys),
            word=word,
            d=len(group),
            tips=",".join(map(str, group)),
        )


def calculate(records, early, trees, counts=COUNT):
    kmap, zmap, registered, corrected, _ = mapping(records)
    old = originals()
    coverage, series = load(counts)
    tags = {
        j
        for (policy, view, j), data in series.items()
        if (policy, view) == ("all", "paired") and any(a in X for a, c in data)
    }
    n = len(tags)
    out = []
    for j, ((gene, raw), name) in enumerate(zip(numerical(trees, "z24-loci"), GENES, strict=True)):
        ensure(gene == name, "unmatched locus")
        if j not in tags:
            continue
        tags.remove(j)
        text = (early / ("2.1-" + gene + ".tree")).read_bytes()
        ensure(sha256(text).hexdigest() == old["2.1", gene]["sha256"], "old data changed")
        k, _ = old_tree(text, kmap)
        z = integers(raw, zmap)
        out.extend(project(coverage, series, registered, corrected, k, z, j))
    ensure(not tags, "missing paired cohort")
    return {
        "partition": out,
        "summary.json": dump(
            dict(version=VERSION, loci=n, groups=len(out), tips=sum(row["d"] for row in out))
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--records", type=Path, required=True)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or OUTSIDE, calculate(a.records, a.early, a.trees, a.counts), not a.out))
