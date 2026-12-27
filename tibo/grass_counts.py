"""G35 exact four-way counts, including changes on the very same ordered quartet."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import prod
from struct import Struct

from .benchmark import deliver
from .grass_trees import COLUMNS, HOME, ORDERS, PANELS, Panel, indices
from .systematics import dump, ensure, tsv
from .window_counts import DIRECTIONS

CELLS = HOME / "counts"
WORDS = "ABCU"  # A=XZ B=XY C=YZ U=unresolved
BASELINE = "42b77915d95ad729ce81093fe29b18ee080a944ca210327ef1e571def6d4effc"
BLOCK = Struct("<4I")


def measure(groups, models, withdraw=False):
    """Intersect leaf visibility first. Return sizes, margins, joint sparse cells, and deletions."""
    ensure(models and len(groups) == 4 and min(groups) >= 0, "missing model or invalid quartet zone")
    used = 0
    for arm in groups:
        ensure(not (used & arm), "overlapping quartet zones")
        used |= arm
    pool = models[0].pool
    for model in models[1:]:
        pool &= model.pool
    x, z, y, d = tuple(arm & pool for arm in groups)
    sizes = tuple(v.bit_count() for v in (x, z, y, d))
    n = len(models)
    totals = [[0] * 4 for _ in models]
    joint = Counter()
    if not all(sizes):
        return sizes, list(map(tuple, totals)), joint, [{} for _ in models]
    losses = [{t: [0] * 4 for t in indices(x | z | y | d)} for _ in models] if withdraw else []
    masks = [[Counter() for _ in range(4)] for _ in models] if withdraw else []
    for a, b, c in product(indices(x), indices(z), indices(y)):
        lane = [m.directions(a, b, c, d) for m in models]
        for i, side in enumerate(lane):
            for col, value in enumerate(side):
                if not value:
                    continue
                size = value.bit_count()
                totals[i][col] += size
                if withdraw:
                    loss = losses[i]
                    loss[a][col] += size
                    loss[b][col] += size
                    loss[c][col] += size
                    masks[i][col][value] += 1
        # D is the outer group. Intersect its disjoint direction masks across sources.
        if n > 1:
            pieces = [("", d)]
            for side in lane:
                pieces = [
                    (name + sign, v & h) for name, v in pieces for sign, h in zip(WORDS, side) if v & h
                ]
            for name, value in pieces:
                joint[name] += value.bit_count()
    full = prod(sizes)
    if n > 1:
        ensure(sum(joint.values()) == full, "unpaired quartet")
    after = []
    for i, row in enumerate(totals):
        ensure(sum(row) == full, "invalid directional sum")
        if n > 1:
            ensure(
                [sum(v for key, v in joint.items() if key[i] == code) for code in WORDS] == row,
                "unmatched margin",
            )
        if not withdraw:
            continue
        loss = losses[i]
        for col, counts in enumerate(masks[i]):
            for h, times in counts.items():
                for tip in indices(h):
                    loss[tip][col] += times
        by_tip = {}
        for tip, values in loss.items():
            new = tuple(i - j for i, j in zip(row, values, strict=True))
            ensure(min(new) >= 0, "deleted too many votes")
            by_tip[tip] = new
        for arm, size in zip((x, z, y, d), sizes, strict=True):
            subset = [loss[t] for t in indices(arm)]
            ensure(
                all(sum(v) == full // size for v in subset) and list(map(sum, zip(*subset))) == row,
                "withdrawal partition changed",
            )
        after.append(by_tip)
    return sizes, list(map(tuple, totals)), joint, after


def count_row(panel, gene, test, sizes, margin):
    return dict(
        panel=panel, gene=gene, test=test, **dict(zip(COLUMNS, sizes)), **dict(zip(DIRECTIONS, margin))
    )


def native(q):
    for panel, gene in q.order:
        model = q.trees[panel, gene]
        for key, groups in q.questions.items():
            sizes, margin, _, _ = measure(groups, (model,))
            yield count_row(panel, gene, key, sizes, margin[0])


def paired(q, mode, sides):
    for gene in q.shared(sides):
        models = [q.trees[s, gene] for s in sides]
        for key, groups in q.questions.items():
            sizes, _, joint, _ = measure(groups, models)
            yield dict(
                mode=mode,
                gene=gene,
                test=key,
                **dict(zip(COLUMNS, sizes)),
                cells=",".join(f"{seq}:{joint[seq]}" for seq in sorted(joint)),
            )


def unpack(row, n):
    cells = {}
    for part in row["cells"].split(",") if row["cells"] else ():
        word, number = part.split(":")
        ensure(
            len(word) == n and set(word) <= set(WORDS) and word not in cells and int(number) > 0,
            "invalid joint state",
        )
        cells[word] = int(number)
    ensure(sum(cells.values()) == prod(int(row[k]) for k in COLUMNS), "invalid joint denominator")
    return cells


def margins(cells, n):
    totals = [[0] * 4 for i in range(n)]
    for word, v in cells.items():
        for row, k in zip(totals, word, strict=True):
            row[WORDS.index(k)] += v
    return list(map(tuple, totals))


def run(out=CELLS, verify=True):
    q = Panel()
    local = list(native(q))
    ensure(sha256(tsv(local).encode()).hexdigest() == BASELINE, "independent path count mismatch")
    cross = [r for mode, sides in ORDERS.items() for r in paired(q, mode, sides)]
    summary = {}
    for side in PANELS:
        items = [r for r in local if r["panel"] == side]
        summary[side] = {
            "tests": len(items),
            "measured": sum(bool(r["x"] * r["z"] * r["y"] * r["d"]) for r in items),
            "quartets": sum(sum(r[k] for k in DIRECTIONS) for r in items),
        }
    for mode, sides in ORDERS.items():
        items = [r for r in cross if r["mode"] == mode]
        summary[mode] = {
            "sides": list(sides),
            "genes": len(q.shared(sides)),
            "tests": len(items),
            "measured": sum(bool(r["cells"]) for r in items),
            "quartets": sum(prod(r[k] for k in COLUMNS) for r in items),
        }
    return deliver(out, {"native": local, "paired": cross, "summary.json": dump(summary)}, verify)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path

    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, help="write to a new directory instead of checking the frozen counts"
    )
    options = parser.parse_args()
    print(run(options.out or CELLS, options.out is None))
