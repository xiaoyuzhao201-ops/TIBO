"""G62. Query a condition or validate paired, distinct-tree and layout counts."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .boundary_input import LAYERS
from .character import RATES, ROOTS, frontiers, optimum
from .early_decisions import source
from .histories import load
from .placement_results import PRIMARY, TREATMENTS, observations
from .reference_query import read, select_anchor
from .reference_spaces import INPUT
from .resolution_domains import assignment, setup
from .resolution_inverse import Inverse, parse
from .resolution_results import RESULTS, VERSION, frozen, identity, spaces, summary
from .resolution_thresholds import (
    INDEPENDENT,
    OUTPUT,
    check_table,
    distribution,
    key,
    threshold_terms,
    weighted,
)
from .resolution_witness import check_refinement, replace
from .sensitivity_results import PANELS
from .systematics import dump, ensure, rows


def condition(r):
    return *key(r), r["cost"]


def result(r):
    terms = tuple(tuple(map(int, t.split(","))) for t in r["optima"].split("|"))
    ensure(
        terms == tuple(sorted(set(terms)))
        and all(len(v) == 3 and v[0] in (0, 1) and min(v) >= 0 for v in terms),
        "bad tie set",
    )
    return int(r["score"]), terms


def values(text):
    return tuple(
        result(dict(zip(("score", "optima"), x.split(":"), strict=True))) for x in text.split(";")
    )


def load_tree_table(folder=RESULTS):
    trees = {}
    for r in read(folder, "examples"):
        digest = sha256(r["newick"].encode()).hexdigest()
        prefix = "t62-" if folder == RESULTS else "q62-"
        ensure(
            r["id"] == prefix + digest[:20]
            and digest == r.get("sha256", digest)
            and r["id"] not in trees,
            "bad example identity",
        )
        trees[r["id"]] = r["newick"]
    return trees


def history(r, parts):
    j, num = int(r["part"]), int(r["placement"])
    ensure(0 <= j < len(parts) and 0 <= num < parts[j].count, "placement outside region")
    space = parts[j]
    return space, assignment(space, setup(space, {})[-1], num)


def verify_spectrum(chen=None):
    raw = load(chen) if chen else None
    geometries = dict(spaces())
    hard = frozen()
    classes = {r["id"]: r["values"] for r in read(RESULTS, "classes")}
    ensure(all(k == identity(v) for k, v in classes.items()), "bad reachability ID")
    options = {k: values(v) for k, v in classes.items()}
    used = set()
    trees = load_tree_table()
    examples = set()
    tree_hist = defaultdict(Counter)
    pair_hist = defaultdict(Counter)
    answers = defaultdict(Counter)
    layouts = defaultdict(Counter)
    inverses = {}
    checks = Counter()
    size = {}
    for r in read(RESULTS, "regions"):
        c = key3(r)
        j = int(r["part"])
        ensure(0 <= j < len(geometries[c]) and (c, j) not in size, "invalid region")
        ensure(int(r["placements"]) == geometries[c][j].count, "region size changed")
        size[c, j] = int(r["pairs"])
    ensure(len(size) == sum(map(len, geometries.values())), "missing region")
    for r in read(RESULTS, "layouts"):
        k = condition(r)
        branch = r["reachable"]
        used.add(branch)
        point = result(r), options[branch]
        count = int(r["placements"])
        ensure(
            point not in layouts[k] and count > 0 and max(q[0] for q in point[1]) <= point[0][0],
            "bad layout class",
        )
        j = int(r["part"])
        parts = geometries[k[:3]]
        ensure(
            0 <= j < len(parts) and 0 <= int(r["placement"]) < parts[j].count, "unknown placement"
        )
        layouts[k][point] = count
        checks["layout_classes"] += 1
    ensure(used == classes.keys(), "unused group")
    for r in read(RESULTS, "spectrum"):
        k = condition(r)
        label = k[:3]
        parts = geometries[label]
        point = result(r)
        ensure(
            point not in tree_hist[k] and 0 < int(r["trees"]) <= int(r["pairs"]),
            "invalid tree class",
        )
        for col, hist in (("trees", tree_hist), ("pairs", pair_hist), ("admits", answers)):
            hist[k][point] = int(r[col])
        a, b = RATES[k[-1]]
        ensure(
            all(
                (k[-2] == "free" or int(k[-2]) == z) and a * x + b * y == point[0]
                for z, x, y in point[1]
            ),
            "wrong score",
        )
        j = int(r["part"])
        ensure(
            0 <= j < len(parts) and 0 <= int(r["placement"]) < parts[j].count,
            "infeasible placement",
        )
        ensure(bool(r["tree"]) == (k[3:] == PRIMARY), "missing primary example")
        if r["tree"]:
            if label not in inverses:
                inverses[label] = Inverse(parts)
            space, choice = history(r, parts)
            examples.add(r["tree"])
            example = parse(trees[r["tree"]])
            ensure(
                check_refinement(example, space.realize(choice)) == 361,
                "not a complete binary tree",
            )
            n, region, minimum = inverses[label].recover(example)
            ensure(n <= int(r["pairs"]), "impossible multiplicity")
            if raw:
                obs = observations(raw["g28_" + k[1]], k[3])
                actual = frontiers(replace(example, {u: obs.get(u) for u in space.check()}))
                ensure(optimum(actual, *k[-2:]) == point, "different empirical score")
            checks["tree_checks"] += 1
            checks["multiple_layouts"] += int(n > 1)
        checks["tree_classes"] += 1
    ensure(examples == trees.keys(), "unreferenced tree")
    checks["distinct_examples"] = len(examples)
    summaries = {}
    for r in read(RESULTS, "summary"):
        k = condition(r)
        ensure(k not in summaries, "repeated condition")
        counts, expected = summary(tree_hist[k], pair_hist[k], layouts[k], hard.pop(k))
        ensure(
            counts == answers[k] and all(int(r[x]) == n for x, n in expected.items()),
            "wrong summary",
        )
        c = k[:3]
        ensure(
            sum(size[c, j] for j in range(len(geometries[c]))) == expected["pairs"],
            "lost region weight",
        )
        summaries[k] = r
    ensure(
        not hard
        and len(summaries) == 5328
        and summaries.keys() == tree_hist.keys() == pair_hist.keys() == layouts.keys(),
        "unknown condition",
    )
    primary = [
        {k: v for k, v in r.items() if k != "peak"}
        for k, r in summaries.items()
        if k[3:] == PRIMARY
    ]
    ensure(primary == list(rows(source(RESULTS, "primary.tsv"))), "different primary list")
    checks.update(conditions=len(summaries), geometries=len(geometries))
    for count, hist in (("pairs", pair_hist), ("trees", tree_hist)):
        folder = INDEPENDENT / count
        n = 0
        for r in read(folder, "spectrum"):
            expected = hist[condition(r)].pop(result(r))
            ensure(expected == int(r[count]), "independent count differs")
            n += 1
        ensure(
            n == checks["tree_classes"] and not any(hist.values()), "incomplete independent check"
        )
        checks["independent_" + count] = n
    return summaries, checks


def key3(r):
    return r["panel"], r["layer"], r["representative"]


def verify(chen=None):
    for folder in (RESULTS, OUTPUT, INDEPENDENT / "pairs", INDEPENDENT / "trees"):
        for f in json.loads((folder / "manifest.json").read_text()):
            source(folder, f)
    summaries, checks = verify_spectrum(chen)
    table = {key(r): r for r in read(OUTPUT, "support")}
    for measure in ("trees", "pairs"):
        mapping = distribution(INDEPENDENT, measure)
        check_table(INDEPENDENT, measure, mapping)
        ensure(mapping.keys() == table.keys() and len(mapping) == 1776, "missing cost envelope")
        for k, bucket in mapping.items():
            row = table[k]
            ensure(
                all(row[t] == v for t, v in threshold_terms(bucket).items())
                and int(row["never_" + measure]) == bucket[None],
                "different threshold summary",
            )
            for cost, rates in RATES.items():
                known = summaries[(*k, cost)]
                ensure(
                    sum(bucket.values()) == int(known[measure]) == int(row[measure])
                    and weighted(bucket, Fraction(*rates)) == int(known["one_gain_" + measure]),
                    "different fixed cost mass",
                )
    crossings = list(rows(source(OUTPUT, "crossings.tsv")))
    samples = load_tree_table(OUTPUT)
    ensure(
        len(crossings) == 4 and {r["tree"] for r in crossings} == samples.keys(),
        "incomplete crossings",
    )
    baseline = {k[1]: parts for k, parts in spaces() if k[0] == "g40" and not k[2]}
    for r in crossings:
        parts = baseline[r["layer"]]
        tree = parse(samples[r["tree"]])
        s, owners = history(dict(r, part="0"), parts)
        check_refinement(tree, s.realize(owners))
        ensure(Inverse(parts).recover(tree)[0] == int(r["multiplicity"]), "different layout count")
    if chen:
        from .benchmark import deliver
        from .resolution_thresholds import generate

        deliver(OUTPUT, generate(chen), True)
    return dict(
        version=VERSION,
        **checks,
        continuous=len(table),
        crossings=len(crossings),
        rescored=bool(chen),
    )


def query(
    panel="g40",
    layer="strict",
    reference="",
    treatment="native",
    root="0",
    cost="1:1",
    example="",
    counts=False,
    probe=None,
    show_layouts=False,
):
    ensure(
        panel in PANELS
        and layer in LAYERS
        and treatment in TREATMENTS
        and root in ROOTS
        and cost in RATES,
        "bad condition",
    )
    ensure(not reference or panel == "g40", "reference withdrawals use only the G40 panel")
    name, records = select_anchor(reference)
    if panel == "g40":
        (selection,) = (
            r for r in read(INPUT, "index") if r["anchor"] == name and r["layer"] == layer
        )
        rep = selection["representative"]
    else:
        rep = ""
        selection = dict(
            policy="split_deferred" if layer == "working" else "split",
            hard_feasible=int(layer == "strict"),
        )
    c = panel, layer, rep, treatment, root, cost
    (info,) = (r for r in read(RESULTS, "summary") if condition(r) == c)
    (support,) = (r for r in read(OUTPUT, "support") if key(r) == c[:-1])
    items = [r for r in read(RESULTS, "spectrum") if condition(r) == c]
    info.pop("peak")
    data = dict(
        version=VERSION,
        condition=selection,
        reference=records,
        summary=info,
        vector_order=["root", "gains", "losses"],
        support={k: support[k] for k in ("any_support", "all_support")},
        outcome=[
            {
                k: r[k]
                for k in (
                    ("score", "optima", "admits", "tree", "trees", "pairs")
                    if counts
                    else ("score", "optima", "admits", "tree")
                )
                if r[k]
            }
            for r in items
        ],
        explanation="Counts use labeled layouts, layout/refinement pairs and distinct rooted binary trees. Admitting layouts overlap. No probabilities.",
    )
    if int(selection["hard_feasible"]) == 0:
        data["diagnostic"] = (
            "The full hard constraints are incompatible. All conflicting endpoints have been deferred."
        )
    if probe is not None:
        ensure(probe > 0, "ratio must be positive")
        data["one_gain"] = {"ratio": str(probe)}
        for m in ("pairs", "trees"):
            data["one_gain"][m] = str(weighted(distribution(INDEPENDENT, m)[c[:-1]], probe))
    if show_layouts:
        choices = {r["id"]: r["values"] for r in read(RESULTS, "classes")}
        data["layouts"] = [
            dict(
                score=r["score"],
                optima=r["optima"],
                placements=r["placements"],
                possible=choices[r["reachable"]],
            )
            for r in read(RESULTS, "layouts")
            if condition(r) == c
        ]
    crossings = []
    if panel == "g40" and not rep and (treatment, root) == PRIMARY[:2]:
        crossings = [r for r in rows(source(OUTPUT, "crossings.tsv")) if r["layer"] == layer]
        data["crossings"] = [
            {k: v for k, v in r.items() if counts or k not in ("pairs", "trees")} for r in crossings
        ]
    if example:
        parts = next(parts for label, parts in spaces() if label == c[:3])
        if example.startswith("q62-"):
            (row,) = (r for r in crossings if r["tree"] == example)
            text = load_tree_table(OUTPUT)[example]
            row = dict(row, part=0)
        else:
            (row,) = (r for r in items if r["tree"] == example)
            text = load_tree_table()[example]
        space, assignment0 = history(row, parts)
        tree = parse(text)
        check_refinement(tree, space.realize(assignment0))
        number, region, canonical = Inverse(parts).recover(tree)
        data["example"] = dict(
            newick=text,
            placement=assignment0,
            multiplicity=number,
            minimum=canonical,
            minimum_part=region,
        )
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel", choices=PANELS, default="g40")
    p.add_argument("--layer", choices=LAYERS, default="strict")
    p.add_argument("--reference", default="", help="G28 anchor or member record")
    p.add_argument("--treatment", choices=TREATMENTS, default="native")
    p.add_argument("--root", choices=ROOTS, default="0")
    p.add_argument("--cost", choices=tuple(RATES), default="1:1")
    p.add_argument("--example", default="")
    p.add_argument("--counts", action="store_true", help="exact pair and tree counts per outcome")
    p.add_argument("--layouts", action="store_true")
    p.add_argument(
        "--ratio", type=Fraction, help="one-gain support at a positive rational cost ratio"
    )
    p.add_argument("--verify", action="store_true")
    p.add_argument("--chen", type=Path)
    a = p.parse_args()
    if a.chen and not a.verify:
        p.error("--chen is for --verify")
    try:
        print(
            dump(
                verify(a.chen)
                if a.verify
                else query(
                    a.panel,
                    a.layer,
                    a.reference,
                    a.treatment,
                    a.root,
                    a.cost,
                    a.example,
                    a.counts,
                    a.ratio,
                    a.layouts,
                )
            )
        )
    except (KeyError, ValueError) as e:
        p.error(str(e))
