"""G32 primary, full-exterior and same-accession controls with matched triples."""

from collections import Counter
from itertools import product

from .kew3 import INPUTS, E, S
from .paired_trees import (
    DIR,
    DUAL,
    FOCI,
    NODES,
    TABLE,
    Metric,
    Regions,
    local_views,
    marginals,
    panel,
    transition,
)
from .quartet_rows import direction
from .registry import verify_files
from .systematics import ensure, rows

COMPARISONS = ("S_E_near", "S_E_all", "S3_S4_near")
CHANGED = tuple(j for j in range(16) if j // 4 != j % 4)
SWITCHED = tuple(j for j in CHANGED if 3 not in divmod(j, 4))


def summary(seq):
    return dict(
        triples=sum(seq),
        changed=sum(seq[j] for j in CHANGED),
        switched=sum(seq[j] for j in SWITCHED),
        gained=sum(seq[12:15]),
        lost=sum(seq[3:12:4]),
        **dict(zip(TABLE, seq, strict=True)),
    )


def dual_view(plan, tree, entry):
    for pair, (a, b) in DUAL.items():
        counts = [0] * 4
        for i, j in product(plan.restrict(a, tree.present), plan.restrict(b, tree.present)):
            counts[direction(tree.d, S, E, i, j)] += 1
        yield dict(**entry, panel=pair, n=sum(counts), **dict(zip(DIR, counts, strict=True)))


def count(tree, focal, node, groups):
    if focal not in tree.present:
        return [0] * 4
    result = [0] * 4
    for a, b, c in product(*groups):
        result[panel(tree.d, node, focal, a, b, c)] += 1
    return result


def fixed(plan, tree, node, groups, entry):
    for a, b, c in product(*groups):
        r1, r2, r3 = plan.ordinal((a, b, c))
        yield dict(
            **entry,
            r1=r1,
            r2=r2,
            r3=r3,
            **{k: DIR[panel(tree.d, node, f, a, b, c)] for k, f in FOCI.items()},
        )


def ledger(progress=False):
    verify_files(INPUTS, ("kew4.tsv.gz", "regions.tsv", "sources.json"))
    plan = Regions()
    transfers = []
    pairs = []
    joint = []
    specified = []
    single = []
    for i, gene, tree, visible, second in local_views(plan):
        if progress and i % 50 == 0:
            print("locus", i, gene, flush=True)
        keys = {"gene": gene, "ordinal": i}
        visit = set(FOCI.values()) | plan.local
        t = Metric(tree, visit)
        ensure(t.present == visible, "different projected leaves")
        both = visible.issuperset(FOCI.values())
        if both:
            pairs.append(dict(**keys, **t.focal_pairs()))
            joint.extend(dual_view(plan, t, keys))
            if i:
                t4 = Metric(second, visit)
        for node in NODES:
            entry = dict(**keys, node=node)
            groups = plan.arms(node, visible)
            totals = {}
            for code, a in FOCI.items():
                counts = totals[code] = count(t, a, node, groups)
                single.append(
                    dict(
                        **entry,
                        focus=code,
                        together=int(both),
                        present=int(a in visible),
                        r1=len(groups[0]),
                        r2=len(groups[1]),
                        r3=len(groups[2]),
                        n=sum(counts),
                        **dict(zip(DIR, counts, strict=True)),
                    )
                )
            if not both:
                continue
            seen = list(fixed(plan, t, node, groups, entry))
            for row in seen:
                refs = tuple(plan.inverse[row[col]] for col in ("r1", "r2", "r3"))
                absent = [] if not i else [n for n, k in enumerate((S, *refs)) if k not in t4.present]
                row["S4"] = DIR[panel(t4.d, node, S, *refs)] if i and not absent else ""
                row["missing4"] = ",".join(map(str, absent)) if i else "species"
            specified.extend(seen)
            for label in COMPARISONS:
                if label == "S3_S4_near":
                    if not i:
                        continue
                    other = t4
                    f = S
                    shared = visible & t4.present
                    arms = plan.arms(node, shared)
                else:
                    other = t
                    f = E
                    shared = visible
                    arms = plan.arms(node, visible, broad=(label == "S_E_all"))
                n0, n1, n2 = map(len, arms)
                ready = f in shared
                groups_n = n0 * n1 * n2 * ready
                counts = transition(t.d, other.d, node, S, f, arms) if groups_n else [0] * 16
                ensure(groups_n == sum(counts), "matching dimensions")
                if label == "S3_S4_near":
                    freq = Counter(f"{r['S']}_{r['S4']}" for r in seen if r["S4"])
                    ensure([freq[k] for k in TABLE] == counts, "matched old and new direction")
                    retained = Counter(f"{r['S']}_{r['E']}" for r in seen if r["S4"])
                    same = [retained[k] for k in TABLE]
                    ensure(
                        marginals(same)[0] == marginals(counts)[0],
                        "unequal S3 in exploratory comparison",
                    )
                    transfers.append(
                        dict(
                            **entry,
                            comparison="S_E_restricted",
                            first=n0,
                            second=n1,
                            focus=int(ready),
                            d=n2,
                            **summary(same),
                        )
                    )
                if label == "S_E_near":
                    ensure(len(seen) == sum(counts) > 0, "missing common reference")
                    freq = Counter(f"{r['S']}_{r['E']}" for r in seen)
                    ensure(
                        [freq[k] for k in TABLE] == counts
                        and marginals(counts) == (tuple(totals["S"]), tuple(totals["E"])),
                        "transition margins",
                    )
                transfers.append(
                    dict(
                        **entry,
                        comparison=label,
                        first=n0,
                        second=n1,
                        focus=int(ready),
                        d=n2,
                        **summary(counts),
                    )
                )
    ensure(
        len(single) == 354 * 4
        and len(specified) == 1495 + 3423 + 102
        and len(joint) == 134
        and len(pairs) == 67
        and len(transfers) == 66 * 8 + 4,
        "incomplete G32 evidence",
    )
    return {
        "swaps": transfers,
        "allpairs": pairs,
        "dual": joint,
        "fixed": specified,
        "individual": single,
    }


def equal_records(found, source, keys, fields):
    def label(r):
        return tuple(str(r[k]) for k in keys)

    source_rows = list(rows(source))
    indexed = {label(r): r for r in source_rows}
    ensure(len(indexed) == len(source_rows), "duplicate reference")
    for r in found:
        expected = indexed.pop(label(r))
        ensure(
            all(str(r[k]) == expected[k] for k in fields),
            f"review disagrees {source.name} at {label(r)}",
        )
    ensure(not indexed, "unmatched review rows")


def check_independent(items, near, broad):
    gk = ("gene", "node")
    equal_records(
        (dict(r, n=r["triples"]) for r in items["swaps"] if r["comparison"] == "S_E_near"),
        near / "near.tsv",
        gk,
        ("ordinal", "n", *TABLE),
    )
    equal_records(items["dual"], near / "dual.tsv", ("gene", "panel"), ("ordinal", "n", *DIR))
    equal_records(items["fixed"], near / "fixed.tsv", (*gk, "r1", "r2", "r3"), ("ordinal", "S", "E"))
    equal_records(
        (r for r in items["swaps"] if r["comparison"] in COMPARISONS),
        broad / "transitions.tsv",
        (*gk, "comparison"),
        ("first", "second", "focus", "d", "triples", *TABLE),
    )
    reviews = {(r["gene"], r["scope"]): r for r in rows(broad / "se.tsv")}
    for r in items["allpairs"]:
        item = reviews.pop((r["gene"], "all"))
        ensure(
            all(str(r[k]) == item[k] for k in ("visible", "pairs", "together", "split", "unresolved")),
            "full pair totals",
        )
    for r in items["dual"]:
        node = NODES[list(DUAL).index(r["panel"])]
        item = reviews.pop((r["gene"], node))
        ensure(
            int(r["n"]) == int(item["pairs"])
            and int(r["AB"]) == int(item["together"])
            and int(r["U"]) == int(item["unresolved"])
            and int(r["AC"]) + int(r["AD"]) == int(item["split"])
            and int(r["AC"]) == int(item["s_first"])
            and int(r["AD"]) == int(item["s_second"]),
            "local pair totals",
        )
    ensure(not reviews, "missing twin controls")
