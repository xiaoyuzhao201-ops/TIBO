"""Read and decompose matched Kew observations. All comparisons are exact."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as F
from math import prod
from pathlib import Path

from .benchmark import deliver
from .kew3 import META, catalog
from .kew_prior import COLUMNS, COUNTS, INPUTS
from .kew_transitions import (
    AMOUNTS,
    BOUNDS,
    DATA,
    FLAGS,
    LABELS,
    OUT,
    TABLE,
    VERSION,
    margins,
    movements,
    questions,
    selected,
)
from .quartet_rows import direction, distances, integers
from .registry import verify_files
from .systematics import check_file, dump, ensure, rows, tsv
from .window_counts import DIRECTIONS, SIDES, WINDOWS, decimal, exact

HALVES = ("all", "half0", "half1")


def avg(items):
    return sum(items, F()) / len(items)


def minus_one(items):
    return (sum(items, F()) - max(items)) / (len(items) - 1)


def render(items):
    return decimal(avg(items)) if items else ""


def mark(entries):
    # Fixed direction of the original, full-panel contrast.
    return decimal(minus_one(entries)) if len(entries) > 1 else ""


def directed(B, i, j):
    """Directly connect two resolution categories, even on persistent polytomies."""
    a, b = margins(B)
    n = sum(B)
    floor = max(0, a[i] + b[j] - n)
    observed = B[4 * i + j]
    ensure(n and observed >= floor and i != j, "impossible shared count")
    return F(observed, n), F(floor, n), F(a[i], n), F(b[j], n)


def measures(t, half, observations, choice):
    n = len(observations)
    total = sum(sum(r) for r in observations)
    concepts = (*AMOUNTS, *BOUNDS)
    metrics = [movements(r) for r in observations]
    plain = {
        "test": t,
        "part": half,
        "usable": n,
        "choices": total,
        "with_switch": sum(bool(r["switched"]) for r in metrics),
    }
    for c in concepts:
        values = [F(v[c], sum(tab)) for v, tab in zip(metrics, observations, strict=True)]
        plain[c + "_count"] = sum(v[c] for v in metrics)
        plain[c] = render(values)
        plain[c + "_drop"] = mark(values)
        if c == "switched":
            plain["switch_majority"] = int(avg(values) > F(1, 2)) if n else ""
            plain["switch_robust"] = int(minus_one(values) > F(1, 2)) if n > 1 else ""
    ensure(sum(plain[k + "_count"] for k in AMOUNTS) == total, "incomplete movement profile")
    fields = (
        "actual",
        "forced",
        "actual_drop",
        "forced_drop",
        "from_drop",
        "to_drop",
        "guarantee",
        "actual_majority",
        "actual_robust",
    )
    f = {}
    if int(choice["M_opposed"]) and observations:
        a = LABELS.index(choice["M_left"])
        b = LABELS.index(choice["M_right"])
        actual, bounds, first, second = zip(*(directed(tab, a, b) for tab in observations), strict=True)
        f = {
            "actual": render(actual),
            "forced": render(bounds),
            "actual_drop": mark(actual),
            "forced_drop": mark(bounds),
            "from_drop": mark(first),
            "to_drop": mark(second),
        }
        f["actual_majority"] = int(avg(actual) > F(1, 2))
        if len(actual) > 1:
            f["actual_robust"] = int(minus_one(actual) > F(1, 2))
            conservative = minus_one(first) + minus_one(second) - 1
            ensure(
                minus_one(actual) >= minus_one(bounds) >= conservative, "invalid matched lower bound"
            )
            f["guarantee"] = decimal(max(F(), conservative))
            if half == "all":
                ensure(
                    minus_one(first) > F(1, 2) and minus_one(second) > F(1, 2) and conservative > 0,
                    "not a pair of opposed votes",
                )
        elif half == "all":
            raise ValueError("opposition cannot be observed just once")
    return {**plain, **{x: f.get(x, "") for x in fields}}


def separate(t, s, observations, old):
    """Split a change of mean into same-locus additions and extra measurable loci."""
    parts = defaultdict(list)
    changed = []
    for i, (base, extra) in enumerate(observations):
        m = sum(base)
        d = sum(extra)
        if m + d == 0:
            continue
        native = tuple(x + y for x, y in zip(base, extra, strict=True))
        parts["N"].append((i, native))
        if m:
            ensure(
                all(
                    F(a, m + d) == F(b, m) * F(m, m + d) + F(c, m + d)
                    for a, b, c in zip(native, base, extra, strict=True)
                ),
                "wrong new material weights",
            )
            parts["M"].append((i, base))
            parts["S"].append((i, native))
            if d:
                changed.append((i, extra))
        else:
            parts["E"].append((i, native))
    means = {}
    result = {
        "test": t,
        "side": s,
        "expanded": len(changed),
        "added_on_M": sum(sum(r) for _, r in changed),
    }
    for w in WINDOWS:
        values, means[w], _ = exact(parts[w])
        expected = old[t, s, w]
        ensure(all(str(v) == expected[k] for k, v in values.items()), "different G33 profile")
        result[w] = values["vote"]
        result["n_" + w] = len(parts[w])
    a = len(parts["M"])
    b = len(parts["E"])
    ensure(a > 0 and a + b == len(parts["N"]), "unexpected support")
    for label in DIRECTIONS:
        m = means["M"][label]
        same = means["S"][label]
        own = means["N"][label]
        value = means["E"].get(label)
        e = F(b, a + b) * (value - same) if b else F()
        effect = same - m
        ensure(own - m == effect + e, "incorrect decomposition")
        for w in WINDOWS:
            result[w + "_" + label] = decimal(means[w][label]) if parts[w] else ""
        result["material_" + label] = decimal(effect)
        result["loci_" + label] = decimal(e)
        result["total_" + label] = decimal(own - m)
    return result


def verify_witnesses(folder, plans, order):
    registered = {int(r["left"]): r["runs"] for r in rows(META / "pairs.tsv.gz")}
    lookup = {}
    for r in rows(folder / "witnesses.tsv"):
        t = r["test"]
        tips = tuple(int(r[k]) for k in COLUMNS)
        ensure(
            t in plans
            and t not in lookup
            and r["gene"] in order
            and all(
                i in plans[t][c] and r[c + "_run"] == registered[i]
                for c, i in zip(COLUMNS, tips, strict=True)
            ),
            "unmatched witness",
        )
        detected = []
        for side in SIDES:
            d = distances(integers(r[side + "_tree"].encode("ascii")))
            ensure(set(d) == set(tips), "witness tree mismatch")
            value = direction(d, *tips)
            ensure(value < 3 and LABELS[value] == r[side], "witness direction")
            detected.append(value)
        ensure(detected[0] != detected[1], "not a switch")
        lookup[t] = r
    return lookup


def pairwise(folder=DATA, independent=None):
    verify_files(folder, ("matched.tsv.gz", "additional.tsv.gz", "witnesses.tsv", "source.json"))
    info = json.loads((folder / "source.json").read_bytes())
    ensure(
        info["version"] == VERSION
        and info["g33"] == check_file(COUNTS / "manifest.json")
        and info["trial_sha256"] == json.loads((COUNTS / "index.json").read_bytes())["trial_sha256"],
        "source version",
    )
    choices = selected()
    plans = questions()
    old = {
        (r["test"], r["side"], r["window"]): r
        for r in rows(COUNTS / "panels.tsv.gz")
        if r["test"] in plans
    }
    genes = [g for _, g in catalog()[1:]]
    wit = verify_witnesses(folder, plans, genes)
    joint = rows(folder / "matched.tsv.gz")
    extra = rows(folder / "additional.tsv.gz")
    other = iter(rows(independent / "joint.tsv")) if independent else None
    total = 0
    cases = []
    ext = []
    locus = []
    for t, arms in plans.items():
        present = {}
        additional = {s: [] for s in SIDES}
        witness = wit.get(t)
        for i, g in enumerate(genes):
            r = next(joint)
            ensure((r["test"], r["gene"]) == (t, g), "joint table order")
            active = tuple(int(r[k]) for k in COLUMNS)
            table = tuple(int(r[k]) for k in TABLE)
            n = sum(table)
            ensure(
                n == prod(active) == int(r["n"])
                and all(0 <= x <= len(arms[c]) for c, x in zip(COLUMNS, active, strict=True)),
                "impossible common coverage",
            )
            if other:
                e = next(other)
                ensure(
                    e["test"] == t
                    and e["gene"] == g
                    and tuple(int(e[k.upper()]) for k in TABLE) == table,
                    "independent count mismatch",
                )
            total += n
            record = movements(table)
            if n:
                present[i] = table
                if record["switched"] and witness:
                    ensure(
                        g == witness["gene"]
                        and table[4 * LABELS.index(witness["left"]) + LABELS.index(witness["right"])]
                        > 0,
                        "not the earliest switched gene",
                    )
                    witness = None
                    wit.pop(t)
                elif record["switched"]:
                    ensure(t not in wit, "missed witness")
            detail = dict(test=t, gene=g, n=n, **record)
            for side, v in zip(SIDES, margins(table), strict=True):
                add = next(extra)
                ensure((add["test"], add["gene"], add["side"]) == (t, g, side), "expansion order")
                sizes = tuple(int(add[k]) for k in COLUMNS)
                increment = tuple(int(add[k + "_added"]) for k in LABELS)
                ensure(
                    min(increment) >= 0
                    and all(
                        j <= k <= len(arms[c]) for c, j, k in zip(COLUMNS, active, sizes, strict=True)
                    )
                    and n + sum(increment) == prod(sizes),
                    "inconsistent larger sample",
                )
                additional[side].append((v, increment))
                detail[side + "_window"] = "S" if n else "E" if prod(sizes) else "missing"
                for label, availability in (("M", active), ("N", sizes)):
                    detail[side + "_missing_" + label] = "".join(
                        c for c, k in zip(COLUMNS, availability, strict=True) if k == 0
                    )
            locus.append(detail)
        for half in HALVES:
            subset = [v for i, v in present.items() if half == "all" or i % 2 == int(half[-1])]
            cases.append(measures(t, half, subset, choices[t]))
        for side in SIDES:
            ext.append(separate(t, side, additional[side], old))
    ensure(
        not wit and not info["no_witness"] and len(list(rows(folder / "witnesses.tsv"))) == len(plans),
        "witness coverage",
    )
    ensure(
        next(joint, None) is None
        and next(extra, None) is None
        and (other is None or next(other, None) is None),
        "surplus records",
    )
    ensure(
        info["total"] == total == 31008734433
        and sum(bool(r["n"]) for r in locus) == info["measured"] == 8267,
        "wrong observation coverage",
    )
    if independent:
        second = {r["test"]: r for r in rows(independent / "witness.tsv")}
        for r in rows(folder / "witnesses.tsv"):
            alt = second.pop(r["test"])
            ensure(
                all(
                    alt[k.upper() if k in COLUMNS else k].lower() == r[k]
                    for k in ("gene", *COLUMNS, *SIDES)
                ),
                "different earliest quartet",
            )
        ensure(not second, "unexpected witness")
    return cases, ext, locus


def edition(folder=OUT, verify=True, independent=None):
    cases, ext, locus = pairwise(independent=independent)
    choices = selected()
    by_test = {r["test"]: r for r in cases if r["part"] == "all"}
    context = []
    keys = set()
    for r in rows(INPUTS / "cases.tsv.gz"):
        for zone in ("base", "a", "b"):
            t = r[zone]
            if t in choices:
                keys.add(t)
                context.append(
                    {
                        "node": r["node"],
                        "old_strict": r["strict"],
                        "branch": r["published"],
                        "b_sha256": r["b_sha256"],
                        "zone": zone,
                        "test": t,
                    }
                )
    ensure(keys == choices.keys(), "test without crossing")
    scopes = list(choices.values())
    topics = defaultdict(set)
    for r in context:
        topics[r["node"]].add(r["test"])
    stats = {
        "version": VERSION,
        "inputs": check_file(DATA / "manifest.json"),
        "test_count": len(choices),
        "nodes": len(topics),
        "each_flag": {k: sum(int(r[k]) for r in scopes) for k in FLAGS},
        "primary_entries": len(locus),
        "measured": sum(bool(r["n"]) for r in locus),
        "any_switch": sum(bool(r["switched"]) for r in locus),
        "only_switched": sum(r["switched"] == r["n"] > 0 for r in locus),
        "newly_unresolved": sum(bool(r["to_u"]) for r in locus),
        "choices": sum(r["n"] for r in locus),
        "weights": {k: sum(r[k] for r in locus) for k in (*AMOUNTS, *BOUNDS)},
    }
    focus = [
        dict(**r, **{k: v for k, v in by_test[t].items() if k != "test"})
        for t, r in sorted(choices.items())
    ]
    primary = [r for r in focus if int(r["M_opposed"])]
    stats["opposed_matched"] = {
        "tests": len(primary),
        "targets": sum(any(int(choices[t]["M_opposed"]) for t in group) for group in topics.values()),
        "switched_majority": sum(r["switch_majority"] for r in primary),
        "switched_robust": sum(r["switch_robust"] for r in primary),
        "direct_majority": sum(r["actual_majority"] for r in primary),
        "direct_robust": [r["test"] for r in primary if r["actual_robust"]],
    }
    deliver(
        folder,
        dict(
            loci=locus,
            panels=cases,
            **{
                "queries.tsv": tsv(focus),
                "coverage.tsv": tsv(ext),
                "contexts.tsv": tsv(context),
                "summary.json": dump(stats),
            },
        ),
        verify,
    )
    return stats


def query(t, gene=None):
    ensure(t in selected(), "not a G34 test")
    item = next(r for r in rows(OUT / "queries.tsv") if r["test"] == t)
    out = {
        "version": VERSION,
        "summary": item,
        "contexts": [r for r in rows(OUT / "contexts.tsv") if r["test"] == t],
        "halves": [r for r in rows(OUT / "panels.tsv.gz") if r["test"] == t and r["part"] != "all"],
        "coverage": [r for r in rows(OUT / "coverage.tsv") if r["test"] == t],
        "witness": next(r for r in rows(DATA / "witnesses.tsv") if r["test"] == t),
    }
    if gene:
        ensure(gene in {n for _, n in catalog()[1:]}, "unknown gene identifier")

        def relevant(path):
            return [r for r in rows(path) if r["test"] == t and r["gene"] == gene]

        (row,) = relevant(DATA / "matched.tsv.gz")
        (status,) = relevant(OUT / "loci.tsv.gz")
        out["locus"] = {
            "gene": gene,
            "sizes": [int(row[c]) for c in COLUMNS],
            "matrix_order": LABELS,
            "transitions": [[int(row[a + "_" + b]) for b in LABELS] for a in LABELS],
            "status": status,
            "increment": relevant(DATA / "additional.tsv.gz"),
        }
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("test", nargs="?")
    p.add_argument("--locus")
    p.add_argument("--verify", action="store_true")
    p.add_argument("--independent", type=Path)
    args = p.parse_args()
    if args.verify:
        if args.locus or args.test:
            p.error("choose test or verification")
        print(dump(edition(independent=args.independent)), end="")
    elif args.independent or (args.locus and not args.test):
        p.error("specify --verify with --independent and a test with --locus")
    elif args.test:
        print(dump(query(args.test, args.locus)), end="")
    else:
        print((OUT / "summary.json").read_text(encoding="utf-8"), end="")


if __name__ == "__main__":
    main()
