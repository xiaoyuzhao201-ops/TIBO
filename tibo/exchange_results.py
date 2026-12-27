"""Exact, locus-weighted G32 decision tables and diagnostic controls."""

from collections import defaultdict
from fractions import Fraction

from .exchange import CHANGED, COMPARISONS, SWITCHED, check_independent, ledger
from .kew3 import HOME, VERSION
from .paired_trees import DIR, FOCI, NODES, Q1, TABLE, marginals
from .systematics import dump, ensure, rows, tsv

EXPLORATORY = "S_E_restricted"


def rates(counts):
    values = list(counts)
    ensure(all(len(row) == 4 and min(row) >= 0 for row in values), "invalid quartet tally")
    measured = [row for row in values if sum(row)]
    n = len(measured)
    flags = "missing" if not n else "single" if n == 1 else "undecided"
    result = {}
    for j, k in enumerate(DIR):
        series = [Fraction(c[j], sum(c)) for c in measured]
        total = sum(series)
        result[k] = str(total / n) if n else ""
        if j != 3:
            minimum = (total - max(series)) / (n - 1) if n > 1 else None
            result["min_" + k] = str(minimum) if minimum is not None else ""
            if minimum is not None and minimum > Fraction(1, 2):
                flags = k
    return dict(usable=n, instances=sum(map(sum, measured)), vote=flags, **result)


def part(items, label):
    if label == "species":
        return [r for r in items if not r["ordinal"]]
    return [
        r for r in items if r["ordinal"] and (label == "all" or r["ordinal"] % 2 == int(label == "odd"))
    ]


def progressions(swaps):
    grouped = defaultdict(list)
    for r in swaps:
        grouped[r["node"], r["comparison"]].append(r)
    for (node, comparison), block in sorted(grouped.items()):
        samples = (
            ("all", "odd", "even", "species")
            if comparison in COMPARISONS[:2]
            else ("all", "odd", "even")
        )
        for scope in samples:
            items = part(block, scope)
            active = [r for r in items if r["triples"]]
            n = len(active)
            ensure(n, "missing G32 subset")
            margins = [marginals(tuple(r[k] for k in TABLE)) for r in active]
            old, new = (rates(x[j] for x in margins) for j in (0, 1))
            ensure(
                old["instances"] == new["instances"] and old["usable"] == new["usable"] == n,
                "unequal support",
            )

            def count(field, raw=active):
                return sum(t[field] for t in raw)

            means = {k: sum(Fraction(r[k], r["triples"]) for r in active) / n for k in TABLE}
            ensure(sum(means.values()) == 1, "transition mean")
            changed = sum(means[TABLE[i]] for i in CHANGED)
            switched = sum(means[TABLE[i]] for i in SWITCHED)
            ensure(
                sum(Fraction(r["changed"], r["triples"]) for r in active) == n * changed
                and count("changed") == count("switched") + count("lost") + count("gained"),
                "non-additive changes",
            )
            yield dict(
                node=node,
                comparison=comparison,
                part=scope,
                possible=len(items),
                loci=n,
                missing=len(items) - n,
                triples=count("triples"),
                changed_loci=sum(bool(r["changed"]) for r in items),
                unchanged=count("triples") - count("changed"),
                changed=count("changed"),
                switched=count("switched"),
                resolved_to_u=count("lost"),
                u_to_resolved=count("gained"),
                mean_change=str(changed),
                mean_switch=str(switched),
                **{
                    prefix + k: v
                    for prefix, data in (("from_", old), ("to_", new))
                    for k, v in data.items()
                    if k not in ("instances", "usable")
                },
                **{k: str(v) for k, v in means.items()},
            )


def status(items):
    for node in NODES:
        for code in FOCI:
            panel = [r for r in items if r["node"] == node and r["focus"] == code and r["ordinal"]]
            for segment, block in [
                ("shared", [r for r in panel if r["together"]]),
                ("unique", [r for r in panel if r["present"] and not r["together"]]),
                ("native", panel),
            ]:
                for half in ("all", "odd", "even"):
                    subset = part(block, half)
                    columns = rates(tuple(t[k] for k in DIR) for t in subset)
                    visible = sum(t["present"] for t in subset)
                    yield dict(
                        node=node,
                        focus=code,
                        scope=segment,
                        part=half,
                        rows=len(subset),
                        absent=len(subset) - visible,
                        no_references=visible - columns["usable"],
                        **columns,
                    )


def dual_stats(items):
    for key in sorted({r["panel"] for r in items}):
        for scope in ("all", "odd", "even", "species"):
            selected = [r for r in part(items, scope) if r["panel"] == key]
            totals = {k: sum(r[k] for r in selected) for k in DIR}
            yield dict(
                panel=key,
                part=scope,
                **{"count_" + k: v for k, v in totals.items()},
                **rates(tuple(t[k] for k in DIR) for t in selected),
            )


def reference_weights(fixed, independent):
    # Conditional groups were chosen by occupancy alone.
    triplets = defaultdict(list)
    for r in fixed:
        if r["ordinal"]:
            triplets[r["node"], tuple(r[k] for k in ("r1", "r2", "r3"))].append(r)
    ensure(len(triplets) == 102, "incomplete fixed controls")
    extra = []
    for n, keys in (
        (Q1, [(55, 37, 36), (55, 38, 36), (55, 41, 36)]),
        (NODES[1], [(47, 55, 38), (52, 55, 38)]),
    ):
        overlap = set.intersection(*({r["gene"] for r in triplets[n, key]} for key in keys))
        ensure(len(overlap) == (35 if n == Q1 else 56), "wrong overlap")
        for key in keys:
            extra.append(
                (
                    n,
                    key,
                    "shared" + str(len(overlap)),
                    [r for r in triplets[n, key] if r["gene"] in overlap],
                )
            )
    groups = [(n, t, "fixed", items) for (n, t), items in sorted(triplets.items())] + extra
    lookup = {
        (r["node"], r["reference"], r["scope"], r["half"], r["focus"]): r
        for r in rows(independent / "weights.tsv")
        if r["scope"] in ("fixed", "shared35", "shared56")
    }
    for node, t, kind, block in groups:
        label = ",".join(map(str, t))
        for segment in ("all", "odd", "even"):
            subset = part(block, segment)
            for code in FOCI:
                scored = rates(tuple(int(r[code] == d) for d in DIR) for r in subset)
                expect = lookup.pop((node, label, kind, segment, code))
                ensure(
                    scored["usable"] == int(expect["units"])
                    and all(
                        v == expect[k] for k, v in scored.items() if k not in ("usable", "instances")
                    ),
                    "different fixed control",
                )
                yield dict(
                    node=node,
                    reference=label,
                    scope=kind,
                    part=segment,
                    focus=code,
                    changes=sum(r["S"] != r["E"] for r in subset),
                    **scored,
                )
    ensure(not lookup, "untested fixed weights")


def audit_summaries(summary, weights, near, broad):
    primary = {(r["node"], r["comparison"], r["part"]): r for r in summary}
    originals = list(rows(broad / "summary.tsv"))
    expected = {k for k in primary if k[1] != EXPLORATORY and k[2] != "species"}
    ensure(
        len(originals) == len(expected)
        and {(r["node"], r["comparison"], r["part"]) for r in originals} == expected,
        "incomplete independent summaries",
    )
    for old in originals:
        new = primary[old["node"], old["comparison"], old["part"]]
        for k, v in old.items():
            k = k.replace("_call", "_vote")
            ensure(str(new[k]) == v, "broad summary " + k)
    for r in rows(near / "weights.tsv"):
        k = (r["node"], "S_E_near", r["half"])
        if r["scope"] == "gene":
            x = primary[k]
            prefix = "from_" if r["focus"] == "S" else "to_"
            ensure(
                all(x[prefix + c] == r[c] for c in (*DIR, "vote", "min_AB", "min_AC", "min_AD")),
                "different gene weights",
            )
        if r["scope"] in ("triple", "pooled"):
            group = [
                s
                for s in weights
                if s["node"] == r["node"]
                and s["focus"] == r["focus"]
                and s["scope"] == "fixed"
                and s["part"] == "all"
            ]
            for c in DIR:
                v = [(Fraction(s[c]), s["usable"] if r["scope"] == "pooled" else 1) for s in group]
                ensure(
                    sum(a * b for a, b in v) / sum(b for a, b in v) == Fraction(r[c]),
                    "different other weight",
                )


def conclusions(summary, individual, pairs):
    stats = {}
    for n in NODES:
        entry = next(
            r
            for r in summary
            if r["node"] == n and r["part"] == "all" and r["comparison"] == "S_E_near"
        )
        for code, role in (("S", "from_"), ("E", "to_")):
            rec = next(
                r
                for r in individual
                if r["part"] == "all"
                and r["scope"] == "shared"
                and r["node"] == n
                and r["focus"] == code
            )
            ensure(
                all(rec[k] == entry[role + k] for k in (*DIR, "vote", "min_AB", "min_AC", "min_AD")),
                "individual measurements",
            )
        verdicts = [entry[k + "_vote"] for k in ("from", "to")]
        decision = (
            "retained"
            if verdicts == ["AB", "AB"]
            else ("counter" if any(x in ("AC", "AD") for x in verdicts) else "open")
        )
        stats[n] = {
            "primary": decision,
            "originally_included": n == Q1,
            "S": verdicts[0],
            "E": verdicts[1],
            "changes": entry["changed"],
            "loci": entry["changed_loci"],
        }
    complete = [r for r in pairs if r["ordinal"]]
    all_counts = {k: sum(r[k] for r in complete) for k in ("pairs", "together", "split", "unresolved")}
    all_counts["split_loci"] = [r["gene"] for r in complete if r["split"]]
    all_counts["unresolved_loci"] = [r["gene"] for r in complete if r["unresolved"]]
    all_counts["together_mean"] = str(
        sum(Fraction(r["together"], r["pairs"]) for r in complete) / len(complete)
    )
    return {
        "version": VERSION,
        "decisions": stats,
        "all_pairs": all_counts,
        "inferences": [r for r in summary if r["part"] == "all"],
    }


def products(raw=None, near=HOME / "independent", broad=HOME / "broad", progress=False):
    data = raw if raw is not None else ledger(progress)
    check_independent(data, near, broad)
    summary = list(progressions(data["swaps"]))
    individual = list(status(data["individual"]))
    weights = list(reference_weights(data["fixed"], near))
    audit_summaries(summary, weights, near, broad)
    main = conclusions(summary, individual, data["allpairs"])
    return {
        **data,
        "conditional.tsv": tsv(summary),
        "focus.tsv": tsv(individual),
        "dual.tsv": tsv(dual_stats(data["dual"])),
        "references": weights,
        "summary.json": dump(main),
    }
