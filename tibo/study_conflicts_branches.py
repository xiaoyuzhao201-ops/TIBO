"""G45. Trace 23 induced branches, then replay all archived aggregate outcome classes."""

from collections import Counter, defaultdict

from .boundary_input import LAYERS, Design
from .boundary_logic import FLAGS, Framework
from .boundary_trace import compelling, supports
from .branch_histories import VERSION, analyze, branches
from .branch_masks import Cube, at
from .branch_support import margins
from .character import RATES, ROOTS, compact
from .histories import Slice
from .placement_input import STRATEGY
from .placement_results import TREATMENTS
from .sensitivity_results import PANELS
from .study_conflicts import tables
from .study_followup_decisions import agrees, index
from .study_positions_spaces import slices
from .systematics import dump
from .validate import require


def structures(files, out):
    old = slices(files)
    rows = defaultdict(list)
    for r in files.read("g42.positions.unique"):
        rows[r["view"]].append(r)
    views = {r["view"]: Slice(rows.pop(r["view"]), r) for r in files.read("g42.positions.views")}
    origins = {
        (r["layer"], r["id"]): r
        for r in files.read("g40.results.new")
        if r["policy"] == STRATEGY[r["layer"]]
    }
    require(not rows and len(views) == 12, "unexpected G42 trees")
    for layer in LAYERS:
        baseline = branches(old[layer].tree)
        ref = views[f"g40.{layer}.unique"]
        end = branches(ref.tree)
        require(all(end[k] == v for k, v in baseline.items()), "a G29 clade was lost")
        labels = sorted(end.keys() - baseline.keys())
        require(len(labels) == (6 if layer == "working" else 17), "unexpected G45 branch count")
        for j, k in enumerate(labels):
            full = ref.tree.records[k]["origin"]
            row = origins[layer, full]
            require(len(end[k]) == int(row["units"]), "truncated G45 branch")
            out["branches.tsv"].append(
                dict(
                    layer=layer,
                    bit=j,
                    id=k,
                    group=full,
                    **{
                        field: row[field]
                        for field in ("node", "target", "units", "records", "original_ways")
                    },
                )
            )
        masks = {}
        for p in PANELS:
            view = views.pop(f"{p}.{layer}.unique")
            groups = branches(view.tree)
            require(
                view.records == old[layer].records
                and view.coding == old[layer].coding
                and baseline.keys() <= groups.keys()
                and all(end.get(k) == v for k, v in groups.items()),
                "control outside contraction family",
            )
            masks[p] = mask = sum(1 << i for i, k in enumerate(labels) if k in groups)
            out["panels.tsv"].append(
                dict(
                    layer=layer,
                    panel=p,
                    mask=mask,
                    kept=mask.bit_count(),
                    topology=view.info["topology"],
                )
            )
        yield layer, Cube(len(labels)), masks
    require(not views, "unexamined G42 subtrees")


def scores(files):
    families = defaultdict(dict)
    for row in files.read("g45.results.classes"):
        key = tuple(row[k] for k in ("layer", "treatment", "root", "cost"))
        score = int(row["score"])
        tie = tuple(tuple(map(int, v.split(","))) for v in row["optima"].split("|"))
        mask = int(row["masks"], 16)
        require((score, tie) not in families[key] and mask > 0, "repeated or empty G45 class")
        agrees(row, trees=mask.bit_count(), first=(mask & -mask).bit_length() - 1)
        families[key][score, tie] = mask
    return families


def proofs(files, branches):
    d = Design(read=files.read)
    inputs = defaultdict(dict)
    for row in files.read("g40.scores.blocks"):
        inputs[row["layer"]][row["node"], row["block"]] = tuple(int(row[k]) for k in FLAGS)
    for layer in LAYERS:
        frame = Framework(d, layer)
        rule = STRATEGY[layer]
        state = next(frame.analyses(inputs[layer], [rule]))[1]
        targets = {r["node"]: r for r in branches if r["layer"] == layer}
        for k, r in targets.items():
            low, high, n = frame.bounds(k, state)
            require(
                n == 1
                and low == high
                and frame.nodes[k].ways > 1
                and d.group(d.core(k) | low) == r["group"],
                "not a new fixed branch",
            )
        seen = set()
        for item in supports(frame, state, targets):
            r = targets[item["node"]]
            seen.add((item["node"], item["block"]))
            yield dict(layer=layer, policy=rule, bit=r["bit"], **item)
        require(
            seen == {frame.key[i] for n in targets for i in frame.indices[n]},
            "unexplained G45 block",
        )


def support(files, branches):
    causes = list(proofs(files, branches))
    needs = {(r["source_node"], r["source_block"], r["source_action"]) for r in causes}
    wanted = {(r["node"], r["block"]) for r in causes} | {x[:2] for x in needs}
    unit = {r["unit"]: r["block"] for r in files.read("g28.results.units")}
    profiles = []
    for row in files.read("g40.scores.profiles"):
        block = unit[row["unit"]]
        if (row["node"], block) not in wanted:
            continue
        action = compelling(row, "split")
        profiles.append(dict(row, block=block, action=action))
        needs.discard((row["node"], block, action))
    require(not needs, "missing source profile")
    loci = index(files, "g40.counts.markers", "panel", "position")
    cells = list(files.read("g45.support.cells"))
    counts = Counter()
    for r in cells:
        require(loci[r["panel"], r["position"]]["locus"] == r["locus"], "G45 locus substitution")
        counts[r["panel"]] += 1
    require(
        counts
        == {
            p: n * sum(x["panel"] == p for x in profiles)
            for p, n in Counter(k[0] for k in loci).items()
        },
        "missing marker positions",
    )
    meta = dict(
        version=VERSION,
        proofs=len(causes),
        variables=len({(r["layer"], r["node"], r["block"]) for r in causes}),
        profiles=len(profiles),
        cells=len(cells),
        by_mechanism=dict(Counter(r["kind"] for r in causes)),
    )
    tables(
        files,
        "g45.support",
        {
            "proofs": causes,
            "profiles": profiles,
            "cells": cells,
            "margins": list(margins(cells, profiles)),
            "summary.json": dump(meta),
        },
    )


def replay(files):
    out = defaultdict(list)
    outcomes = scores(files)
    controls = index(files, "g42.results.controls", "layer", "panel", "treatment", "root", "cost")
    endpoints = 0
    for layer, cube, masks in structures(files, out):
        for tr in TREATMENTS:
            for cost in RATES:
                for root in ROOTS:
                    sets = outcomes.pop((layer, tr, root, cost))
                    cube.validate(sets)
                    for p, mask in masks.items():
                        r = controls.pop((layer, p, tr, root, cost))
                        score, v = at(sets, mask)
                        agrees(r, unique_score=score, unique_optima=compact(v))
                        if p == "g40":
                            baseline = r
                    params = dict(layer=layer, treatment=tr, root=root, cost=cost)
                    # Recover the list of masks tested from the archived scores.
                    # Do not reconstruct observations or run individual trait models.
                    endpoints += len(analyze(cube, sets, params, baseline, out))
    require(not controls and not outcomes, "unused model or control")
    meta = dict(
        version=VERSION,
        checks=endpoints,
        observed_subsets=sum(r["trees"] for r in out["digests.tsv"]),
        rows={k: len(v) for k, v in out.items()},
    )
    tables(files, "g45.results", dict(out) | {"summary.json": dump(meta)})
    require(
        files.load("g45.results.digests") == files.load("g45.independent.digests"),
        "different G45 enumerations",
    )
    support(files, out["branches.tsv"])
