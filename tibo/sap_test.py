"""G30. Compare recorded gene-tree rows on matched Sapindaceae material sets."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import chain, product
from math import prod

from .quartet_rows import direction, distances, integers
from .registry import verify_files
from .sap_source import (
    G27,
    HOME,
    INPUTS,
    POLICIES,
    SURVEY,
    VERSION,
    join,
    prior_mapping,
    values,
)
from .systematics import dump, ensure, rows, tsv
from .systematics.tree import Index

RESULTS = HOME / "results"
SOURCES = ("raw", "lt10", "astral", "raxml", "kew", "z24", "kew_paired", "z24_paired")
AXES = ("x", "z", "y", "d")
OUTCOMES = ("xz", "xy", "yz", "unresolved")
ZONES = ("C", "DA", "DB", "D", "fixed", "D114")
NODE_IDS = ("i10-n12952", "i10-n12972")


def identified(groups):
    return "q30-" + sha256("|".join(join(s) for s in groups).encode("ascii")).hexdigest()[:20]


class Plan:
    def __init__(self):
        verify_files(INPUTS, ("bindings.tsv", "trees.tsv.gz", "summary.json"))
        all_tips = frozenset(
            int(r["kew"]) for r in rows(INPUTS / "bindings.tsv") if r["status"] == "matched"
        )
        ensure(len(all_tips) == 114, "source scope")
        self.eligible = all_tips
        self.paired = prior_mapping(all_tips)
        scopes = defaultdict(set)
        for r in rows(G27 / "inputs/matching.tsv.gz"):
            if r["peer"] == "nuclear":
                scopes[r["policy"]].add(int(r["left"]))
        fixed = {
            (r["node"], r["branch"]): tuple(int(r[x]) for x in ("x", "z", "y", "common_d"))
            for r in rows(SURVEY / "fixed.tsv")
            if r["source"] == "sap_gene"
        }
        contexts = [r for r in rows(G27 / "inputs/contexts.tsv.gz") if r["node"] in NODE_IDS]
        ensure(
            len(contexts) == 8
            and all(r["peer"] == "nuclear" and r["origin"] == "g23" for r in contexts),
            "different G27 eligibility",
        )
        tests = {r[k] for r in contexts for k in ("base", "a", "b", "common")}
        bank = {r["test"]: r for r in rows(G27 / "inputs/matrix.tsv.gz") if r["test"] in tests}
        self.regions = {}
        self.requests = []
        self.axes = {}
        self.primary = {}
        for ctx in sorted(contexts, key=lambda c: (c["node"], c["branch"], c["policy"])):
            node, opponent, policy = ctx["node"], ctx["branch"], ctx["policy"]
            scope = scopes[policy]
            ensure(
                policy in POLICIES and scope & all_tips == self.paired.keys(), "different assignment"
            )
            data = bank[ctx["base"]]
            sides = tuple(values(data[k]) for k in ("x", "z", "y"))
            outside = scope - set().union(*sides)

            def zone(key, ctx=ctx, sides=sides, outside=outside):
                m = bank[ctx[key]]
                ensure(
                    tuple(values(m[k]) for k in ("x", "z", "y")) == sides,
                    "changing first three regions",
                )
                d = values(m["d"])
                ensure(d <= outside and m["mode"] in ("include", "exclude"), "exterior encoding")
                return d if m["mode"] == "include" else frozenset(outside - d)

            da, db = zone("a"), zone("b")
            ensure(zone("base") == outside and zone("common") == da & db, "wrong G27 exterior")
            control = tuple(frozenset([v]) for v in fixed[node, opponent])
            ensure(
                all(q <= g for q, g in zip(control, (*sides, da & db), strict=True)),
                "fixed quartet drift",
            )
            choices = {
                "C": (*sides, da & db),
                "DA": (*sides, da),
                "DB": (*sides, db),
                "D": (*sides, outside),
                "fixed": control,
                "D114": (*sides, all_tips - set().union(*sides)),
            }
            for label, raw in choices.items():
                groups = tuple(g & all_tips for g in raw)
                ensure(
                    all(groups)
                    and sum(map(len, groups)) == len(set().union(*groups))
                    and groups[1] == {10990},
                    "illegal sampling partition",
                )
                key = identified(groups)
                ensure(self.axes.setdefault(key, groups) == groups, "scope collision")
                self.regions[key] = dict(
                    id=key, **{k: join(v) for k, v in zip(AXES, groups, strict=True)}
                )
                primary = policy == "same_unit" and label == "C"
                if primary:
                    self.primary[key] = (node, opponent)
                self.requests.append(
                    dict(
                        node=node,
                        branch=opponent,
                        policy=policy,
                        zone=label,
                        primary=int(primary),
                        eligible=int(label != "D114"),
                        test=ctx["test"],
                        id=key,
                        **{
                            k + suffix: len(g)
                            for suffix, items in (("_before", raw), ("", groups))
                            for k, g in zip(AXES, items, strict=True)
                        },
                    )
                )
        ensure(
            len(self.primary) == len(fixed) == 4 and len(self.requests) == 48, "incomplete source tests"
        )
        self.extras = {r["id"] for r in self.requests if r["zone"] == "D114"}
        self.keys = tuple(sorted(self.axes))


def votes(counts):
    """Each usable row has weight one. Keep unresolved quartets in its denominator."""
    contributors = []
    for c in counts:
        total = sum(c)
        if not total:
            continue
        contributors.append(tuple(Fraction(x, total) for x in c))
    n = len(contributors)
    means = []
    minima = []
    for i in range(4):
        fractions = [r[i] for r in contributors]
        value = sum(fractions)
        means.append(value / n if n else None)
        minima.append((value - max(fractions)) / (n - 1) if n > 1 else None)
    status = "missing" if not n else "single" if n == 1 else "mixed"
    if n >= 2:
        for i, name in enumerate(OUTCOMES[:3]):
            if minima[i] > Fraction(1, 2):
                status = name
    result = {"usable": n, "direction": status}
    for suffix, series in (("", means), ("_low", minima)):
        for k, v in zip(OUTCOMES, series, strict=True):
            result[k + suffix] = str(v) if v is not None else ""
    return result


def panels():
    inputs = defaultdict(dict)
    for r in rows(INPUTS / "trees.tsv.gz"):
        key = r["source"]
        i = int(r["row"])
        ensure(i not in inputs[key], "duplicate row")
        inputs[key][i] = r
    ensure(
        {k: len(v) for k, v in inputs.items()}
        == {"raw": 343, "lt10": 343, "astral": 1, "raxml": 1, "kew": 353, "z24": 353},
        "panel sizes",
    )
    for key in ("raw", "lt10", "astral", "raxml"):
        for i, r in inputs[key].items():
            d = distances(integers(r["tree"].encode()))
            ensure(len(d) == int(r["tips"]), "author tree")
            yield key, i, "", d, frozenset(d)
    for i, r in inputs["kew"].items():
        s = inputs["z24"][i]
        ensure(r["locus"] == s["locus"], "matched locus mismatch")
        ds = [distances(integers(t["tree"].encode())) for t in (r, s)]
        common = frozenset(ds[0].keys() & ds[1].keys())
        for label, d, record in zip(("kew", "z24"), ds, (r, s), strict=True):
            ensure(len(d) == int(record["tips"]), "control tree")
            yield label, i, r["locus"], d, frozenset(d)
            yield label + "_paired", i, r["locus"], d, common


def count_row(plan, source, i, locus, d, present, totals, withdrawals):
    """Reuse four-point directions within a row. Preserve the sampling key for each distinct question."""
    seen = {}
    for key in plan.keys:
        if source not in SOURCES[:4] and key in plan.extras:
            continue
        complete = plan.axes[key]
        groups = tuple(s & present for s in complete)
        size = tuple(map(len, groups))
        total = prod(size)
        removed = defaultdict(lambda: [0, 0, 0, 0]) if key in plan.primary and source == "raw" else None
        hist = totals[source, key]
        tally = [0, 0, 0, 0]
        if total:
            for members in product(*groups):
                which = seen.get(members)
                if which is None:
                    which = seen[members] = direction(d, *members)
                tally[which] += 1
                hist[members][which] += 1
                if removed is not None:
                    for u in members:
                        removed[u][which] += 1
        if removed is not None:
            for u in chain.from_iterable(complete):
                remaining = tuple(x - y for x, y in zip(tally, removed[u], strict=True))
                ensure(sum(remaining) == prod(len(g - {u}) for g in groups), "material withdrawal")
                withdrawals[key, u].append(remaining)
        ensure(total == sum(tally), "incomplete quartet traversal")
        yield dict(
            id=key,
            source=source,
            row=i,
            locus=locus,
            **dict(zip(AXES, size, strict=True)),
            missing="".join(c for c, n in zip(AXES, size, strict=True) if not n),
            **dict(zip(OUTCOMES, tally, strict=True)),
            total=total,
        )


def summarize(plan, origins, hist, withdrawals):
    """Record full cases and delete-one sensitivity in both weighting schemes."""
    table = []
    quad = []
    removed = []
    for (source, key), cells in sorted(origins.items()):
        counts = [tuple(s[c] for c in OUTCOMES) for s in cells]
        coverage = prod(map(len, plan.axes[key]))
        exact = hist[source, key]
        for unit, records, label, all_n in (
            ("row", counts, "trees", len(cells)),
            ("quartet", exact.values(), "four_leaf_sets", coverage),
        ):
            v = votes(records)
            missing = all_n - v["usable"]
            total = sum(sum(r) for r in records)
            ensure(missing >= 0 and total == sum(r["total"] for r in cells), "denominator mismatch")
            table.append(
                dict(
                    source=source,
                    id=key,
                    weight=unit,
                    possible=all_n,
                    missing=missing,
                    instances=total,
                    **v,
                )
            )
        for q, n in sorted(exact.items()):
            quad.append(
                dict(
                    source=source,
                    id=key,
                    **dict(zip(AXES, q, strict=True)),
                    **dict(zip(OUTCOMES, n, strict=True)),
                    total=sum(n),
                )
            )
    for (key, tip), counts in sorted(withdrawals.items()):
        (role,) = [a for a, g in zip(AXES, plan.axes[key], strict=True) if tip in g]
        removed.append(dict(id=key, tip=tip, side=role, rows=len(counts), **votes(counts)))
    return table, quad, removed


def compare_reviewer(plan, origins, reference):
    mapping = {(r["node"], r["branch"], r["policy"], r["zone"]): r["id"] for r in plan.requests}
    checked = set()
    expected = len(mapping) * (2 + 2 * 343)
    for r in rows(reference / "counts.tsv.gz"):
        pos = tuple(r[f] for f in ("node", "branch", "policy", "zone"))
        i = int(r["row"])
        source = r["source"]
        check = (*pos, source, i)
        ensure(
            check not in checked and source in SOURCES[:4], "duplicate or unexpected independent row"
        )
        checked.add(check)
        actual = origins[source, mapping[pos]][i - 1]
        ensure(
            actual["row"] == i > 0
            and all(str(actual[k]) == r[k] for k in (*AXES, "missing", *OUTCOMES, "total")),
            "different four-leaf tally " + str(check),
        )
    ensure(len(checked) == expected, "comparison coverage")
    return expected


def compare_summaries(plan, origins, history, weights, reference):
    """Compare all weighting, per-quartet distributions and deletion verdicts with the split method."""
    weights = {(r["source"], r["id"], r["weight"]): r for r in weights}

    def locate(r):
        return r["node"], r["branch"], r["policy"], r["zone"]

    mapping = {locate(r): r["id"] for r in plan.requests}
    matched = set()
    for r in rows(reference / "rows.tsv"):
        pos = locate(r)
        source = r["source"]
        ensure((pos, source) not in matched and source in SOURCES[:4], "unexpected reviewer summary")
        matched.add((pos, source))
        s = weights[source, mapping[pos], "row"]
        check = {
            "usable": str(s["usable"]),
            "missing": str(s["missing"]),
            "verdict": "summary" if s["direction"] == "single" else s["direction"],
        }
        for field in OUTCOMES:
            check[field] = str(sum(item[field] for item in origins[source, mapping[pos]]))
            check["mean_" + field] = s[field]
            check["min_" + field] = s[field + "_low"]
        ensure(all(r[k] == v for k, v in check.items()), "weighting differs " + str(pos))
    ensure(len(matched) == len(mapping) * 4, "unreviewed row weights")
    labels = {}
    queries = set()
    for r in rows(reference / "sets.tsv"):
        pos = locate(r)
        k = mapping[pos]
        ensure(
            pos not in queries
            and labels.setdefault(r["set"], k) == k
            and int(r["quartets"]) == prod(map(len, plan.axes[k])),
            "inconsistent quartet set",
        )
        queries.add(pos)
    ensure(
        set(labels.values()) == set(plan.keys)
        and len(labels) == len(plan.keys)
        and queries == set(mapping),
        "missing quartet set",
    )
    check = defaultdict(dict)
    for r in rows(reference / "distribution.tsv.gz"):
        k = labels[r["set"]]
        vector = tuple(int(r[a]) for a in OUTCOMES)
        ensure(vector not in check[k] and int(r["copies"]) > 0, "duplicate quartet distribution")
        check[k][vector] = int(r["copies"])
    totals = {}
    for k in plan.keys:
        vs = Counter(tuple(q) for q in history["raw", k].values())
        missing = prod(map(len, plan.axes[k])) - sum(vs.values())
        if missing:
            vs[(0, 0, 0, 0)] = missing
        ensure(vs == check[k], "quartet distribution differs")
        total = Counter()
        for counts, copies in vs.items():
            if sum(counts) < 2:
                total["insufficient"] += copies
            else:
                label = next(
                    (
                        "robust_" + a
                        for a, v in zip(OUTCOMES[:3], counts[:3], strict=True)
                        if 2 * (v - 1) > sum(counts) - 1
                    ),
                    "mixed",
                )
                total[label] += copies
        totals[k] = total
    queries.clear()
    for r in rows(reference / "quartets.tsv"):
        pos = locate(r)
        k = mapping[pos]
        w = weights["raw", k, "quartet"]
        ensure(
            pos not in queries
            and int(r["total"]) == w["possible"]
            and all(int(r[field]) == w[field] for field in ("usable", "missing"))
            and all(r["mean_" + a] == w[a] for a in OUTCOMES)
            and all(
                int(r[name]) == totals[k][name]
                for name in ("robust_xz", "robust_xy", "robust_yz", "mixed", "insufficient")
            ),
            "quartet weights differ",
        )
        queries.add(pos)
    ensure(queries == set(mapping), "unreviewed quartet weights")
    return sum(sum(t.values()) for t in totals.values())


def matching_effects(plan, origins):
    """Factor the XZ difference within each study into material and locus-set changes.

    Matched loci here require at least one complete jointly visible quartet,
    not just one visible quartet on either side. No author row is aligned by ordinal.
    """
    book = []
    for key in plan.keys:
        if key in plan.extras:
            continue
        for source in ("kew", "z24"):
            own = origins[source, key]
            joint = origins[source + "_paired", key]
            own_by_locus = {r["locus"]: r for r in own}
            shared = {r["locus"] for r in joint if r["total"]}
            ensure(
                len(own_by_locus) == len(own) == len(joint) == 353
                and all(
                    r["total"] <= own_by_locus[r["locus"]]["total"]
                    and all(r[a] <= own_by_locus[r["locus"]][a] for a in OUTCOMES)
                    for r in joint
                ),
                "common coverage",
            )

            def measure(items):
                return votes(tuple(r[c] for c in OUTCOMES) for r in items)

            m = measure(joint)
            s = measure(r for r in own if r["locus"] in shared)
            e = measure(r for r in own if r["locus"] not in shared)
            n = measure(own)
            ensure(
                m["usable"] == s["usable"] == len(shared) and n["usable"] == s["usable"] + e["usable"],
                "window size",
            )
            out = {"id": key, "source": source}
            for label, measurements in (("matched", m), ("same_loci", s), ("extra", e), ("native", n)):
                for name, value in measurements.items():
                    out[label + "_" + name] = value
            for a in OUTCOMES:
                if n["usable"]:
                    ensure(
                        Fraction(n[a]) * n["usable"]
                        == sum(Fraction(f[a]) * f["usable"] for f in (s, e) if f["usable"]),
                        "weighted decomposition",
                    )
                for label, v, w in (("leaves", s, m), ("loci", n, s)):
                    out[label + "_" + a] = (
                        str(Fraction(v[a]) - Fraction(w[a])) if v["usable"] and w["usable"] else ""
                    )
            book.append(out)
    return book


def summarize_direction(plan, table):
    tally = {(r["source"], r["id"], r["weight"]): r for r in table}
    results = []
    for q in plan.requests:
        if q["policy"] != "same_unit" or q["zone"] != "C":
            continue
        key = q["id"]
        r = {"node": q["node"], "branch": q["branch"], "id": key}
        for source in SOURCES:
            s = tally[source, key, "row"]
            if source in ("astral", "raxml"):
                ensure(s["usable"] == 1, "no consensus coverage")
                r[source + "_xz"] = s["xz"]
            else:
                r[source] = s["direction"]
                for name in ("usable", "xz", "xz_low", "unresolved"):
                    r[source + "_" + name] = s[name]
        r["quartet_xz"] = tally["raw", key, "quartet"]["xz"]
        results.append(r)
    return results


def impact(results):
    trees = {}
    status = []
    for level in ("working", "strict"):
        tree = Index(rows(G27 / "results" / (level + ".tsv.gz")))
        choose = set(tree.pre)
        for node in NODE_IDS:
            groups = [r["raw"] for r in results if r["node"] == node]
            adverse = any(x in ("xy", "yz") for x in groups)
            keep = (not adverse) if level == "working" else all(x == "xz" for x in groups)
            (k,) = [k for k in tree.pre if tree.records[k]["source"] == node]
            ensure(tree.children[k] and k != tree.root and groups, "wrong anchor set")
            if not keep:
                choose.remove(k)
            status.append(
                {
                    "layer": level,
                    "node": node,
                    "id": k,
                    "tests": len(groups),
                    "retained": int(keep),
                    "counter": int(adverse),
                }
            )
        trees[level + ".nwk"] = tree.newick(choose)
    return status, trees


def results(plan=None, reference=HOME / "independent", progress=False):
    plan = plan or Plan()
    history = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0]))
    withdrawn = defaultdict(list)
    origins = defaultdict(list)
    for panel, i, locus, d, present in panels():
        if progress and i % 100 == 0 and panel in ("raw", "lt10", "kew"):
            print(panel, i, flush=True)
        for row in count_row(plan, panel, i, locus, d, present, history, withdrawn):
            origins[panel, row["id"]].append(row)
    check = compare_reviewer(plan, origins, reference)
    weights, quads, removed = summarize(plan, origins, history, withdrawn)
    checked_quartets = compare_summaries(plan, origins, history, weights, reference)
    effects = matching_effects(plan, origins)
    main = summarize_direction(plan, weights)
    decisions, trees = impact(main)
    summary = {
        "version": VERSION,
        "contexts": len(plan.requests),
        "different_queries": len(plan.keys),
        "comparisons_checked": check,
        "raw_quartets_checked": checked_quartets,
        "invalid_projection": "D114",
        "control_pairs": len(effects),
        "distinct_counts": sum(map(len, origins.values())),
        "quartets": len(quads),
        "deleted": len(removed),
        "primary": main,
        "layer_decisions": decisions,
    }
    return dict(
        counts=[v for k in sorted(origins) for v in origins[k]],
        weights=weights,
        quartets=quads,
        **{
            "plan.tsv": tsv(plan.requests),
            "regions.tsv": tsv(plan.regions[k] for k in plan.keys),
            "coverage.tsv": tsv(effects),
            "main.tsv": tsv(main),
            "withdrawals.tsv": tsv(removed),
            "impact.tsv": tsv(decisions),
            "summary.json": dump(summary),
        },
        **trees,
    )
