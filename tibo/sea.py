"""Query G29 rooted transition histories or verify the study using public files."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .benchmark import deliver
from .character import RATES, ROOTS, optimum, pareto
from .habitat_trees import HOME, TREES, VERSION, prepare
from .histories import (
    RESULTS,
    SCOPES,
    TRAITS,
    TREATMENTS,
    compare_rates,
    compute,
    slices,
    soft_review,
)
from .registry import verify_files
from .systematics import dump, ensure, rows, tsv

TABLES = (
    "observations",
    "frontiers",
    "exact",
    "regimes",
    "influences",
    "masking",
    "masked_classes",
    "sensitivity",
    "paths",
    "edges",
    "range",
)


def table(name, root=RESULTS):
    return rows(root / (name + ".tsv.gz"))


def parse(s):
    return tuple(tuple(map(int, z.split(","))) for z in s.split("|"))


def index(items, names):
    keys = names.split()
    out = {}
    for row in items:
        k = tuple(row[x] for x in keys)
        ensure(k not in out, "duplicate result " + str(k))
        out[k] = row
    return out


def validate_paths(trees, chains, edges):
    expected = index(chains, "view treatment record")
    packed = defaultdict(list)
    for edge in edges:
        packed[edge["view"], edge["treatment"], edge["record"]].append(edge)
    ensure(expected.keys() == packed.keys(), "missing or extra path")
    for key, item in expected.items():
        view, _, record = key
        tree = trees[view]
        unit = tree.units[record]
        branch = tree.tree.path(unit)[1:]
        histories = [
            tuple(map(int, c.split(","))) if c != "-" else () for c in item["changes"].split("|")
        ]
        ensure(
            int(item["length"]) == len(branch) == len(packed[key])
            and item["unit"] == unit
            and len(histories) == len(set(histories)) == int(item["alternatives"]),
            "path size",
        )
        ensure(
            all(
                tuple(sorted(set(x))) == x and (not x or min(x) > 0 and max(x) <= len(branch))
                for x in histories
            ),
            "invalid change positions",
        )
        for step, edge in enumerate(packed[key], 1):
            child = branch[step - 1]
            ensure(
                int(edge["step"]) == step
                and edge["child"] == child
                and edge["unit"] == unit
                and edge["origin"] == tree.tree.records[child]["origin"],
                "path edge",
            )
            pairs = set()
            for pattern in histories:
                before = sum(i < step for i in pattern) % 2
                after = before ^ int(step in pattern)
                pairs.add(f"{before}{after}")
            ensure(edge["pairs"] == ",".join(sorted(pairs)), "path not equal to achievable histories")


def witnesses(base=HOME / "witness"):
    """Join the concrete examples to every attainable score and direction."""
    trees = {}
    for r in rows(base / "trees.tsv.gz"):
        ref = "w29-" + sha256(r["newick"].encode("ascii")).hexdigest()[:20]
        ensure(ref == r["witness"] and ref not in trees, "incorrect witness ID")
        trees[ref] = r
    expected = {
        (r["view"], r["treatment"], int(r["cost"]), int(g))
        for r in rows(HOME / "refinements/spectra.tsv.gz")
        if r["view"] in ("g27_working", "g27_strict", "g28_working", "g28_strict") and r["root"] == "0"
        for g in r["gains"].split(",")
    }
    matches = defaultdict(list)
    catalog = index(rows(base / "supports.tsv"), "witness view treatment")
    ensure(
        set(catalog)
        == {
            (k, view, t) for k, r in trees.items() for view in r["views"].split(",") for t in TREATMENTS
        },
        "missing witness case",
    )
    for (k, view, treatment), r in catalog.items():
        for gain in map(int, r["gains"].split(",")):
            matches[view, treatment, int(r["cost"]), gain].append(k)
    ensure(len(trees) == 19 and set(matches) == expected and len(matches) == 421, "direction coverage")
    for r in rows(base / "vectors.tsv"):
        key = (r["view"], r["treatment"], int(r["cost"]), int(r["gains"]))
        ensure(
            key in expected
            and key[2] - key[3] == int(r["losses"])
            and r["witnesses"].split(",") == sorted(set(matches[key])),
            "witness index mismatch",
        )
        expected.remove(key)
    ensure(not expected, "incomplete witness index")
    return trees, matches


def verify_public(rebuild=True):
    """Verify public invariants without claiming to have rebuilt unprovided observations."""
    if rebuild:
        deliver(TREES, prepare(), True)
    witnesses()
    trees = slices()
    verify_files(RESULTS, [*(k + ".tsv.gz" for k in TABLES), "summary.json"])
    meta = json.loads((RESULTS / "summary.json").read_text())
    tables = {k: list(table(k)) for k in TABLES}
    ensure(
        meta["version"] == VERSION and meta["records"] == {a: len(b) for a, b in tables.items()},
        "G29 summary",
    )
    base = HOME / "refinements"
    for k, expected in json.loads((base / "hashes.json").read_text()).items():
        p = TREES if k == "nodes.tsv" else base
        data = (
            (p / k).read_bytes()
            if k == "summary.tsv"
            else gzip.decompress((p / (k + ".gz")).read_bytes())
        )
        ensure(sha256(data).hexdigest() == expected, "refinement input or output digest")
    ranges = soft_review(tables["sensitivity"], base)
    ensure(tsv(ranges) == tsv(tables["range"]), "invalid marginal range")
    exact = index(tables["exact"], "view field scope root cost")
    fronts = index(tables["frontiers"], "view field scope root")
    obs = index(tables["observations"], "view field scope")
    changes = defaultdict(list)
    for q in tables["regimes"]:
        changes[q["view"], q["field"], q["scope"], q["root"]].append(
            (int(q["actual_root"]), int(q["gains"]), int(q["losses"]), q["low"], q["high"])
        )
    for name, tree in trees.items():
        for trait in (*TRAITS, "author_form"):
            for scope in SCOPES:
                k = name, trait, scope
                r = obs.pop(k)
                counts = list(map(int, r["counts"].split(",")))
                ensure(
                    sum(counts) == int(r["observed"]) == len(tree.records) - int(r["unknown"]),
                    "observation count",
                )
                if trait == "author_form":
                    for root in ROOTS:
                        for cost in ("equal", "ordered"):
                            x = exact[name, trait, scope, root, cost]
                            ensure(
                                all(
                                    len(v) == 5
                                    and (root == "free" or str(v[0]) == root)
                                    and min(v) >= 0
                                    and v[0] < 4
                                    and sum(v[1:]) <= int(x["score"])
                                    for v in parse(x["optima"])
                                ),
                                "form vector",
                            )
                    continue
                front = tuple(parse(fronts.pop((*k, p))["points"]) for p in ("0", "1"))
                ensure(all(pareto(points) == points for points in front), "unreduced frontier")
                for root in ROOTS:
                    for cost in RATES:
                        x = exact[name, trait, scope, root, cost]
                        val, vecs = optimum(front, root, cost)
                        ensure(
                            val == int(x["score"]) and parse(x["optima"]) == vecs, "frontier optimum"
                        )
                    ensure(tuple(changes.pop((*k, root))) == compare_rates(front, root), "rate ranges")
    ensure(not fronts and not obs and not changes and len(exact) == 5148, "unrecognized parameters")
    for r in tables["sensitivity"]:
        if r["treatment"] != "native":
            continue
        ref = exact[r["view"], "marine", "all", r["root"], "1:1"]
        ensure(
            (ref["score"], ref["optima"]) == (r["hard"], r["hard_optima"]), "primary history mismatch"
        )
    validate_paths(trees, tables["paths"], tables["edges"])
    counts = Counter((r["view"], r["model"], r["change"]) for r in tables["influences"])
    for q in tables["masking"]:
        a, b = q["view"], q["model"]
        s, d = counts.pop((a, b, "score"), 0), counts.pop((a, b, "directions"), 0)
        ensure(
            int(q["changed_score"]) == s
            and int(q["changed_directions_only"]) == d
            and int(q["tests"]) == int(q["unchanged"]) + s + d,
            "masking effects",
        )
    ensure(not counts, "influence without tree")
    return meta


def query(name, trait="marine", scope="all", root="0", treatment="native", rate=None):
    views = {r["view"]: r for r in rows(TREES / "views.tsv")}
    ensure(name in views, "unknown view. See --list")
    ensure(
        root in ROOTS
        and scope in SCOPES
        and trait in (*TRAITS, "author_form")
        and treatment in TREATMENTS,
        "unknown treatment",
    )
    main = (trait, scope) == ("marine", "all")
    ensure(treatment == "native" or main, "the Ruppia comparison requires marine/all")
    ensure(
        rate is None or trait in TRAITS and treatment == "native" and rate > 0,
        "use positive rates with unmodified binary traits",
    )

    def find(table_name, **criteria):
        return [
            r
            for r in table(table_name)
            if r["view"] == name and all(r[k] == v for k, v in criteria.items())
        ]

    result = {
        "version": VERSION,
        "view": views[name],
        "trait": trait,
        "scope": scope,
        "treatment": treatment,
        "root": root,
    }
    if treatment == "native":
        (result["observations"],) = find("observations", field=trait, scope=scope)
        result["hard"] = find("exact", field=trait, scope=scope, root=root)
        if trait in TRAITS:
            result["regimes"] = find("regimes", field=trait, scope=scope, root=root)
            if rate is not None:
                candidates = {
                    (r, x, y): rate * x + y
                    for row in find("frontiers", field=trait, scope=scope)
                    if root in ("free", row["root"])
                    for r in (int(row["root"]),)
                    for x, y in parse(row["points"])
                }
                score = min(candidates.values())
                result["hard_at_rate"] = {
                    "ratio": str(rate),
                    "cost": str(score),
                    "optima": [k for k, v in candidates.items() if v == score],
                }
    if main:
        (result["equal_cost"],) = find("sensitivity", root=root, treatment=treatment)
        (result["ranges"],) = find("range", root=root, treatment=treatment)
        result["per_resolution"] = [
            {
                "score": int(r["cost"]),
                "pairs": [[i, int(r["cost"]) - i] for i in map(int, r["gains"].split(","))],
            }
            for r in rows(HOME / "refinements/spectra.tsv.gz")
            if (r["view"], r["treatment"], r["root"]) == (name, treatment, root)
        ]
        if root == "0" and name in ("g27_working", "g27_strict", "g28_working", "g28_strict"):
            _, matching = witnesses()
            result["refinement_examples"] = [
                {
                    "score": cost,
                    "gains": gain,
                    "losses": cost - gain,
                    "trees": sorted(matching[v, t, cost, gain]),
                }
                for v, t, cost, gain in sorted(matching)
                if (v, t) == (name, treatment)
            ]
        if root == "0":
            result["paths"] = find("paths", treatment=treatment)
            result["edges"] = find("edges", treatment=treatment)
            if treatment == "native":
                result["masking"] = find("masking")
                result["influences"] = find("influences")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--list", action="store_true")
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--build", type=Path, metavar="NEW_DIRECTORY")
    mode.add_argument("--summary", action="store_true")
    mode.add_argument(
        "--witness", metavar="W29_ID", help="print the canonical rooted Newick for one example"
    )
    mode.add_argument("view", nargs="?")
    p.add_argument("--chen", type=Path, help="original supplementary ZIP or S1-8 workbook")
    p.add_argument(
        "--audit", type=Path, help="new local directory for the independent --compare checks"
    )
    p.add_argument("--trait", choices=(*TRAITS, "author_form"))
    p.add_argument("--scope", choices=SCOPES)
    p.add_argument("--root", choices=ROOTS)
    p.add_argument("--treatment", choices=TREATMENTS)
    p.add_argument("--rate", help="positive rational ratio of gain cost to loss cost")
    a = p.parse_args()
    if a.chen and not (a.verify or a.build):
        p.error("--chen requires --verify or --build")
    if (a.audit or a.build) and not a.chen:
        p.error("a full replay requires --chen")
    if not a.view and any((a.trait, a.scope, a.root, a.treatment, a.rate)):
        p.error("supply a view for this query")
    if a.verify or a.build:
        if a.verify:
            verify_public()
            print(VERSION, "induced trees, stored orders, scores, spectra and marginal paths verified")
        if a.chen:
            deliver(a.build or RESULTS, compute(a.chen, a.audit), a.verify)
            print(VERSION, "character input loaded and primary results recalculated")
        else:
            print("No S1 attachment supplied. Individual coding and reconstruction were not replayed.")
    elif a.witness is not None:
        trees, _ = witnesses()
        if a.witness not in trees:
            p.error("unknown witness ID")
        print(trees[a.witness]["newick"])
    elif a.summary:
        print((RESULTS / "summary.json").read_text(), end="")
    elif a.list:
        print((TREES / "views.tsv").read_text(), end="")
    else:
        try:
            result = query(
                a.view,
                a.trait or "marine",
                a.scope or "all",
                a.root or "0",
                a.treatment or "native",
                Fraction(a.rate) if a.rate else None,
            )
        except (ValueError, ZeroDivisionError) as error:
            p.error(str(error))
        print(dump(result), end="")


if __name__ == "__main__":
    main()
