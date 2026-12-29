"""G63. Inspect one locus and test an explicit within-cohort substitution of near-arm weights."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

from .benchmark import deliver
from .early_decisions import source
from .early_kew import GENES
from .eminium_comparison import DROP, POLICIES, RESULTS, margins, read
from .eminium_comparison import calculate as scores
from .eminium_contrasts import SIDES, WINDOWS
from .eminium_contrasts import calculate as contrasts
from .eminium_old import COUNT, JOINT, VERSION
from .eminium_outside import OUTSIDE
from .eminium_scan import SCAN, partition
from .eminium_scan import calculate as scan
from .historical_results import grade
from .systematics import dump, ensure, rows


def directions(parts, tipset, drop=0):
    cells = defaultdict(Counter)
    for pairs, word, ids in parts:
        number = len(tipset.intersection(ids))
        if not number:
            continue
        for i, pair in enumerate(pairs):
            if drop in pair:
                continue
            cells[pair][word[2 * i : 2 * i + 2]] += number
    return cells


def histogram(cells):
    return tuple(sum(cell[v] for cell in cells.values()) for v in JOINT)


def query(policy="all", drop=0, locus="", exterior=0, restore=(), exact=False):
    ensure(policy in POLICIES and drop in DROP, "unsupported literal window")
    ensure(not locus or locus in GENES, "unrecognized Gene_ID")
    ensure(not restore or drop, "to restore a site, specify a near-arm deletion")
    ensure(len(set(restore)) == len(restore), "duplicate restoration")
    outside, blocks = partition(OUTSIDE, COUNT)
    allowed = {x for x, flag in outside.items() if not flag or policy == "all"}
    if exterior:
        ensure(exterior in allowed, "unknown, internal, or already omitted exterior")
        allowed.remove(exterior)
    active = set(restore)
    lost = []
    impacted = []
    calls = [[], []]
    count = 0
    local = None
    for j, group in sorted(blocks.items()):
        name = GENES[j]
        old = directions(group, allowed)
        fresh = directions(group, allowed, drop)
        if fresh and name in active:
            ensure(
                old.keys() != fresh.keys(),
                "omitted near-arm reference not visible in restored locus",
            )
            active.remove(name)
            fresh = old
        if name == locus:
            local = dict(
                before={f"{a}/{c}": dict(v) for (a, c), v in sorted(old.items())},
                after={f"{a}/{c}": dict(v) for (a, c), v in sorted(fresh.items())},
            )
        if not fresh:
            lost.append(name)
            continue
        values = histogram(fresh)
        if exterior and any(exterior in ids for pairs, word, ids in group):
            impacted.append(name)
        count += sum(values)
        for target, v in zip(calls, margins(values), strict=True):
            target.append((j, name, v))
    ensure(not active, "restoration requires a surviving locus with both near-arm conditions")
    out = dict(
        version=VERSION,
        node="i10-n00468",
        question="O",
        order="e,A,C,D",
        policy=policy,
        scope="paired literal",
        drop=drop or None,
        exterior=exterior or None,
        restored=list(restore),
        retained=len(calls[0]),
        lost=lost,
        quartets=count,
        visible_exterior_loci=impacted,
    )
    for tree, series in zip(SIDES, calls, strict=True):
        result, raw = grade(series)
        if not exact:
            raw = [
                {
                    k: (float(Fraction(v)) if v else None) if k.startswith(("mean_", "min_")) else v
                    for k, v in r.items()
                }
                for r in raw
            ]
        out[tree] = dict(**result, parts=raw)
    if locus:
        idx = GENES.index(locus)
        (metadata,) = (r for r in read(COUNT, "files") if int(r["position"]) == idx)
        (profile,) = (
            r
            for r in read(COUNT, "coverage")
            if int(r["position"]) == idx and r["policy"] == policy and r["view"] == "paired"
        )
        out["locus"] = dict(files=metadata, registered=profile, nonzero_calls=local)
    return out


def verify():
    for folder in (COUNT, RESULTS, OUTSIDE, WINDOWS, SCAN):
        for file in json.loads((folder / "manifest.json").read_bytes()):
            source(folder, file)
    for folder, generate in ((RESULTS, scores), (WINDOWS, contrasts), (SCAN, scan)):
        deliver(folder, generate(), True)
    checks = {
        (r["policy"], int(r["drop"]), r["tree"]): r
        for r in rows(source(RESULTS, "grades.tsv"))
        if r["view"] == "paired" and r["scope"] == "literal"
    }
    tests = 0
    for mode, drop in product(POLICIES, DROP):
        data = query(mode, drop)
        for tree in SIDES:
            v = checks.pop((mode, drop, tree))
            ensure(
                all(
                    v[k] == str(data[tree][k])
                    for k in ("n", "n_even", "n_odd", "vote", "even", "odd", "unanimous")
                )
                and int(v["quartets"]) == data["quartets"],
                "different display",
            )
            tests += 1
    ensure(not checks, "untested marginal")
    return dict(version=VERSION, local_summaries=tests, raw_trees_read=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--policy", choices=POLICIES, default="all")
    p.add_argument("--drop", type=int, choices=DROP, default=0, help="one near-arm tip")
    p.add_argument("--locus", default="")
    p.add_argument("--exterior", type=int, default=0)
    p.add_argument(
        "--restore",
        action="append",
        default=[],
        help="restore pre-deletion weights at a surviving Gene_ID",
    )
    p.add_argument("--exact", action="store_true")
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    try:
        print(
            dump(
                verify()
                if a.verify
                else query(a.policy, a.drop, a.locus, a.exterior, a.restore, a.exact)
            )
        )
    except ValueError as e:
        p.error(str(e))
