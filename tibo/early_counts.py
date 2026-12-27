"""G36. Compare the same four leaves, in order, across three or four published versions."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

from . import ROOT
from .benchmark import deliver
from .early_kew import GENES, HOME, INPUTS, ROSTER, VERSIONS, signature
from .grass_counts import WORDS
from .grass_trees import COLUMNS, G33, Forks, indices
from .kew_prior import expand
from .quartet_rows import integers
from .registry import verify_files
from .systematics import dump, ensure, rows, tsv

G34 = ROOT / "study/g34"
CELLS = HOME / "counts"
MODES = ("134", "234", "1234", "234x", "1234x")
SIGNALS = ("xz", "xy", "yz", "u")
TREES = "f266e13a4868ebb4d48e21e283af3f4b144fe553856bee4d62d5337610b1c013"


def versions(mode):
    ensure(mode in MODES, "unrecognised version combination")
    return tuple(VERSIONS[int(n) - 1] for n in mode.removesuffix("x"))


def source_tables():
    verify_files(INPUTS, ("source.json", "ledger.tsv.gz", "trees.tsv.gz"))
    data = list(rows(INPUTS / "trees.tsv.gz"))
    ensure(sha256(tsv(data).encode()).hexdigest() == TREES, "unexpected tree edition")
    check = list(rows(INPUTS / "ledger.tsv.gz"))
    for i, g in enumerate(GENES):
        pack = {}
        for j, version in enumerate(VERSIONS):
            row, meta = data[i * 4 + j], check[i * 4 + j]
            ensure(
                row["version"] == meta["version"] == version
                and row["gene"] == meta["gene"] == g
                and sha256(row["tree"].encode("ascii")).hexdigest() == meta["numeric_sha256"],
                "wrong edition, marker or tree",
            )
            pack[version] = (row["tree"].encode("ascii"), meta)
        yield g, pack
    ensure(len(check) == len(data) == len(GENES) * 4, "wrong input count")


class Questions:
    def __init__(self):
        self.pairs = {int(r["left"]): r for r in rows(ROOT / "study/kew3_pair/pairs.tsv.gz")}
        self.tips = sorted(self.pairs)
        self.lookup = {t: i for i, t in enumerate(self.tips)}
        self.ids = {str(k).encode("ascii"): v for k, v in self.lookup.items()}
        self.original = {r["test"]: r for r in rows(G34 / "results/queries.tsv") if r["part"] == "all"}
        self.matrix = {}
        for row in rows(G33 / "inputs/matrix.tsv.gz"):
            k = row["test"]
            if k in self.original:
                arms = expand(row, set(self.pairs))
                self.matrix[k] = tuple(self.mask(arms[name]) for name in COLUMNS)
        self.changed = self.mask(
            int(r["left"])
            for r in rows(ROSTER)
            if r["version"] == "2.1" and r["correction_list"] == "1"
        )
        ensure(
            len(self.pairs) == 7239
            and len(self.original) == 50
            and self.original.keys() == self.matrix.keys()
            and self.changed.bit_count() == 37,
            "registration or topic drift",
        )

    def mask(self, values):
        return sum(1 << self.lookup[t] for t in values)

    def values(self, mask):
        return [self.tips[i] for i in indices(mask)]

    def forest(self, pack):
        models = {}
        for version, (text, meta) in pack.items():
            model = Forks(integers(text, self.ids))
            ensure(
                model.pool.bit_count() == int(meta["used"])
                and signature(self.values(model.pool)) == meta["left_sha256"],
                "projected leaves differ",
            )
            models[version] = model
        return models


def tally(arms, models, remove_mask=0):
    """At the median of three leaf paths, intersect possible partners of the fourth leaf.

    Choose the largest arm as the variable arm. XOR 1 joins X--Z or Y--D.
    XOR 2 joins X--Y or Z--D. XOR 3 joins X--D or Z--Y.
    The code ordering is thus independent of which arm was the largest.
    """
    sizes = tuple(x.bit_count() for x in arms)
    n = prod(sizes)
    retained = tuple(arm & ~remove_mask for arm in arms)
    small = tuple(x.bit_count() for x in retained)
    if not n:
        return sizes, {}, small, {}
    base = max(range(4), key=sizes.__getitem__)
    target = arms[base]
    major = retained[base]
    fixed = tuple(arms[base ^ j] for j in (3, 2, 1))
    both = Counter()
    keep = Counter()
    reduced = small != sizes
    for x, z, y in product(*(indices(a) for a in fixed)):
        # In most forks all variable leaves arrive from one direction.
        parts = [("", target)]
        for model in models:
            lane = model.directions(x, z, y, target)
            current = [(c, h) for c, h in zip(WORDS, lane, strict=True) if h]
            parts = [(key + c, v) for key, m in parts for c, h in current if (v := m & h)]
        clean = reduced and not (((1 << x) | (1 << z) | (1 << y)) & remove_mask)
        for code, mask in parts:
            both[code] += mask.bit_count()
            if clean and (remain := mask & major):
                keep[code] += remain.bit_count()
    if not reduced:
        keep = both
    ensure(sum(both.values()) == n and sum(keep.values()) == prod(small), "incomplete joint table")
    return sizes, both, small, keep


def encoded(cells):
    return ",".join(k + ":" + str(v) for k, v in sorted(cells.items()))


def record(mode, gene, test, missing, sizes, cells):
    ensure(not missing or not any(sizes), "missing tree counted")
    return dict(
        mode=mode,
        gene=gene,
        test=test,
        missing=missing,
        **dict(zip(COLUMNS, sizes, strict=True)),
        counts=encoded(cells),
    )


def constrained(child, parent, width, project):
    totals = Counter()
    for word, value in child.items():
        reduced = project(word)
        ensure(len(reduced) == width, "wrong word length")
        totals[reduced] += value
    ensure(all(value <= parent.get(key, 0) for key, value in totals.items()), "subtable exceeds parent")


def calculate(q):
    pair = {(r["test"], r["gene"]): r for r in rows(G34 / "inputs/matched.tsv.gz")}
    tables = defaultdict(list)
    for i, (gene, pack) in enumerate(source_tables()):
        forest = q.forest(pack)
        for test, original in q.matrix.items():
            baseline = pair[test, gene]
            # G34 order is 4.0 then 3.0. Preserve its cell labels before reversing into 3.0/4.0.
            limits = {
                p + r: int(baseline[b + "_" + a])
                for p, a in zip(WORDS, SIGNALS)
                for r, b in zip(WORDS, SIGNALS)
            }
            ensure(sum(limits.values()) == int(baseline["n"]), "wrong G34 baseline")
            results = {}
            for mode in MODES[:3]:
                sources = versions(mode)
                missing = ",".join(v for v in sources if pack[v][1]["missing_file"] == "1")
                models = [forest[v] for v in sources]
                active = models[0].pool
                for m in models[1:]:
                    active &= m.pool
                arms = tuple(x & active for x in original)
                sizes, cells, small, sensitivity = tally(arms, models, q.changed if "2" in mode else 0)
                ensure(
                    all(x <= int(baseline[k]) for k, x in zip(COLUMNS, sizes)), "extra projected tip"
                )
                constrained(cells, limits, 2, lambda k: k[-2:])
                results[mode] = cells
                tables[mode].append(record(mode, gene, test, missing, sizes, cells))
                if "2" in mode:
                    constrained(sensitivity, cells, len(mode), lambda k: k)
                    results[mode + "x"] = sensitivity
                    tables[mode + "x"].append(
                        record(mode + "x", gene, test, missing, small, sensitivity)
                    )
            constrained(results["1234"], results["134"], 3, lambda k: k[0] + k[2:])
            for suffix in ("", "x"):
                constrained(results["1234" + suffix], results["234" + suffix], 3, lambda k: k[1:])
        if not i or (i + 1) % 25 == 0:
            print(i + 1, gene, flush=True)
    return [r for mode in MODES for r in tables[mode]]


def run(out=CELLS, verify=True):
    q = Questions()
    cells = calculate(q)
    summary = {}
    for mode in MODES:
        data = [r for r in cells if r["mode"] == mode]
        active = [r for r in data if r["counts"]]
        summary[mode] = {
            "order": versions(mode),
            "files": len({r["gene"] for r in data if not r["missing"]}),
            "tests": len({r["test"] for r in active}),
            "rows": len(data),
            "complete": len(active),
            "quartets": sum(prod(r[k] for k in COLUMNS) for r in active),
        }
    return deliver(out, {"windows": cells, "summary.json": dump(summary)}, verify)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="generate in a new folder instead of verifying")
    args = p.parse_args()
    print(run(args.out or CELLS, args.out is None))
