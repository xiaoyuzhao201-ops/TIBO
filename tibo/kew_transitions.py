"""G34. Transitions in the observation of a fixed quartet, not evolutionary events."""

import json
from collections import defaultdict
from math import prod

from . import ROOT
from .benchmark import deliver
from .kew3 import META, bridge
from .kew_prior import COLUMNS, COUNTS, INPUTS, RESULTS, expand
from .kew_votes import Scope, Tapes
from .quartet_rows import direction, distances, encode, integers
from .systematics import check_file, dump, ensure, rows, tsv
from .window_counts import SIDES

HOME = ROOT / "study/g34"
VERSION = "g20261227.34"
FLAGS = ("M_opposed", "N_opposed", "left_flip", "right_flip")
LABELS = ("xz", "xy", "yz", "u")
TABLE = tuple(x + "_" + y for x in LABELS for y in LABELS)


def selected():
    return {
        r["test"]: r
        for r in rows(RESULTS / "contrasts.tsv.gz")
        if int(r["primary"]) and any(int(r[k]) for k in FLAGS)
    }


def questions():
    chosen = selected()
    u = set(bridge().values())
    arms = {r["test"]: expand(r, u) for r in rows(INPUTS / "matrix.tsv.gz") if r["test"] in chosen}
    ensure(len(arms) == len(chosen) == 50, "different question set")
    return dict(sorted(arms.items()))


DATA = HOME / "inputs"
OUT = HOME / "results"
AMOUNTS = ("stable", "switched", "to_u", "from_u", "both_u")
BOUNDS = ("min_changes", "min_switched")


def margins(table):
    ensure(len(table) == 16 and min(table) >= 0, "invalid transition matrix")
    return (
        tuple(sum(table[4 * i : 4 * i + 4]) for i in range(4)),
        tuple(sum(table[j::4]) for j in range(4)),
    )


def movements(table):
    left, right = margins(table)
    matched = sum(table[5 * i] for i in range(3))
    lost = left[3] - table[-1]
    gained = right[3] - table[-1]
    n = sum(table)
    direct = n - table[-1] - matched - gained - lost
    same = sum(min(x, y) for x, y in zip(left[:3], right[:3], strict=True))
    floor = max(0, n - same - left[3] - right[3])
    delta = n - same - min(left[3], right[3])
    ensure(direct >= floor and direct + gained + lost >= delta, "infeasible transition margins")
    return {
        "stable": matched,
        "switched": direct,
        "to_u": gained,
        "from_u": lost,
        "both_u": table[-1],
        "min_changes": delta,
        "min_switched": floor,
    }


def four_leaf(tree, subset, tips=None):
    labels = {str(i if tips is None else tips[i]).encode(): i for i in subset}
    pruned = integers(tree, labels)
    d = distances(pruned)
    ensure(set(d) == set(subset), "absent witness tip")
    return encode(pruned), direction(d, *subset)


def witness(t, trees, raw, arms, inverse, registered):
    gene, left, right = trees
    ids = raw[:4]
    ensure(
        len(set(ids)) == 4 and all(i in arms[c] for i, c in zip(ids, COLUMNS, strict=True)),
        "witness outside scope",
    )
    a_tree, a = four_leaf(left, ids)
    b_tree, b = four_leaf(right, ids, inverse)
    ensure(a != b and a < 3 and b < 3 and tuple(raw[4:]) == (a, b), "not a resolved transition")
    return dict(
        test=t,
        gene=gene,
        **dict(zip(COLUMNS, ids, strict=True)),
        left=LABELS[a],
        right=LABELS[b],
        left_tree=a_tree,
        right_tree=b_tree,
        **{c + "_run": registered[i] for c, i in zip(COLUMNS, ids, strict=True)},
    )


def build(raw, data, trials, folder=None):
    plans = questions()
    keys = list(plans)
    scope = Scope()
    tables = json.loads((COUNTS / "index.json").read_bytes())
    tapes = Tapes(scope, trials, tables["trial_sha256"])
    inverse = {a: b for b, a in bridge().items()}
    ids = {int(r["left"]): r["runs"] for r in rows(META / "pairs.tsv.gz")}
    ensure([g for g, *_ in data] == tapes.meta["loci"], "wrong ordinal")
    all_cells = {
        (t, s, paired): tapes.cells(t, s, paired)
        for t in keys
        for s in SIDES
        for paired in (True, False)
    }
    results = defaultdict(list)
    witnesses = {}
    extras = defaultdict(list)
    grand = 0
    with raw.open("rt", encoding="ascii") as f:
        for i, topos in enumerate(data):
            gene = topos[0]
            for j, t in enumerate(keys):
                v = tuple(map(int, f.readline().split()))
                ensure(len(v) == 28 and v[:2] == (i, j), "order in transition file")
                sizes = v[2:6]
                table = v[6:22]
                point = v[22:]
                check = margins(table)
                n = prod(sizes)
                ensure(n == sum(table), "incorrect total")
                grand += n
                results[t].append(
                    dict(
                        test=t,
                        gene=gene,
                        **dict(zip(COLUMNS, sizes, strict=True)),
                        n=n,
                        **dict(zip(TABLE, table, strict=True)),
                    )
                )
                for col, s in enumerate(SIDES):
                    m = all_cells[t, s, True][i]
                    native = all_cells[t, s, False][i]
                    ensure(
                        sizes + check[col] == m
                        and sum(native[4:]) == prod(native[:4])
                        and all(a <= b for a, b in zip(m, native, strict=True)),
                        "G33 marginal disagreement",
                    )
                    extras[t].append(
                        dict(
                            test=t,
                            gene=gene,
                            side=s,
                            **dict(zip(COLUMNS, native[:4], strict=True)),
                            **{k + "_added": native[idx] - m[idx] for idx, k in enumerate(LABELS, 4)},
                        )
                    )
                if t not in witnesses and movements(table)["switched"]:
                    row = witness(t, topos, point, plans[t], inverse, ids)
                    ensure(table[4 * point[4] + point[5]] > 0, "empty witness direction")
                    witnesses[t] = row
                else:
                    ensure(point == (0, 0, 0, 0, -1, -1), "unexpected witness")
    ensure(sum(len(v) for v in results.values()) == 17650 and grand == 31008734433, "scope changed")
    with raw.open("rb") as stream:
        ensure(sum(1 for _ in stream) == 17650, "extra rows")
    info = {
        "version": VERSION,
        "g33": check_file(COUNTS / "manifest.json"),
        "trial_sha256": tables["trial_sha256"],
        "measured": sum(bool(r["n"]) for batch in results.values() for r in batch),
        "total": grand,
        "no_witness": sorted(plans.keys() - witnesses.keys()),
    }
    deliver(
        folder or DATA,
        dict(
            matched=[r for t in keys for r in results[t]],
            additional=[r for t in keys for r in extras[t]],
            **{
                "witnesses.tsv": tsv(witnesses[t] for t in keys if t in witnesses),
                "source.json": dump(info),
            },
        ),
        folder is None,
    )
    return info
