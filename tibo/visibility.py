"""G61. Change the local Z24 visibility convention and solve the entire working layer."""

import argparse
from collections import defaultdict
from itertools import product
from math import prod
from pathlib import Path

from .benchmark import deliver
from .boundary_input import STUDY, Design
from .boundary_logic import Framework
from .boundary_scores import SCORES as BASE
from .boundary_scores import flags
from .conflict_choices import Partition
from .early_decisions import source
from .intervention import (
    EDGE_FIELDS,
    changes_for,
    edge_map,
    flags_at,
    hard_requests,
    replace,
    shifted,
    status,
)
from .sensitivity_counts import REPLACE
from .sensitivity_results import PANELS, SCORES
from .sensitivity_results import RESULTS as G41
from .systematics import check_file, dump, ensure, rows, tsv

VERSION = "g20261227.61"
HOME = STUDY / "g61"
OUTPUT = HOME / "results"
G43 = STUDY / "g43/results"
G44 = STUDY / "g44/results"
TARGETS = (
    ("i10-n00496", "b49855e3ed099d2c17476"),
    ("i10-n08258", "b9f762e6146f2b4b8524f"),
    ("i10-n08415", "bec33aea327491eb49449"),
)
WINDOWS = ("native", "paired", "balanced", "base_A", "omit")
COLS = ("n", "vote", "n0", "half0", "n1", "half1")
LOCAL = ("n", "vote", "n_even", "even", "n_odd", "odd")


def profiles(d):
    data = {}
    by_node = dict(TARGETS)
    for folder in BASE, SCORES:
        for r in rows(source(folder, "profiles.tsv.gz")):
            n, u = r["node"], r["unit"]
            if n not in by_node or d.block[u] != by_node[n]:
                continue
            key = n, u, r["question"], r["panel"]
            ensure(
                key not in data and d.unit[r["record"]] == u,
                "G40/G41 duplicate or changed observation",
            )
            data[key] = r
    five = {}
    for r in rows(source(G43, "profiles.tsv.gz")):
        k = r["node"], r["unit"], r["question"], r["panel"]
        prior = data[k]
        ensure(
            prior["tip"] == r["tip"]
            and prior["record"] == r["record"]
            and d.block[r["unit"]] == r["block"]
            and (k, r["window"]) not in five,
            "wrong G43 record",
        )
        if r["window"] == "native":
            ensure([r[f] for f in LOCAL] == [prior[f] for f in COLS], "G43 changed source grades")
        five[k, r["window"]] = r
    return data, five


def demands(d, frame, panel, terms, data, five, out):
    by_key = defaultdict(int)
    for j, (node, b) in enumerate(TARGETS):
        i = frame.id[node, b]
        for u in sorted(d.blocks[b]):
            for s, (m, tip) in sorted(d.samples[u].items()):
                base = {"nuclear": "z24-loci", "onekp": "onekp-loci", "chen": "chen-loci"}[s]
                rank = panel if REPLACE.get(panel) == base else base
                for q in ("I", "O"):
                    key = node, u, q, rank
                    orig = data[key]
                    ensure(
                        orig["record"] == m and int(orig["tip"]) == tip, "changed unit reference"
                    )
                    for w in WINDOWS:
                        if s != "nuclear":
                            vals = [orig[c] for c in COLS]
                        elif w == "omit":
                            vals = [""] * 6
                        else:
                            vals = [five[key, w][f] for f in LOCAL]
                        code = flags(q, *vals[1::2]) & 3 if vals[1] else 0
                        by_key[j, w] |= code
                        out["sources"].append(
                            dict(
                                panel=panel,
                                bit=j,
                                node=node,
                                block=b,
                                unit=u,
                                record=m,
                                tip=tip,
                                source=rank,
                                question=q,
                                window=w,
                                **dict(zip(COLS, vals, strict=True)),
                                flag=code,
                            )
                        )
        ensure(by_key[j, "native"] == flags_at(terms, i) == 3, "unexpected local requests")
    return by_key


def schedule():
    yield 0, "native"
    yield from product(range(1, 8), WINDOWS[1:])


def plans(paths):
    ends = {v for pair in paths for v in pair}
    graph = Partition(ends, paths)
    return dict(
        vertices=len(ends),
        components=len(graph.parts),
        maximal=prod(len(g.choices) for g in graph.parts),
        maximum=prod(sum(len(o) == g.largest for o in g.choices) for g in graph.parts),
        min_removed=len(ends) - sum(g.largest for g in graph.parts),
    )


def controls():
    prior = {
        r["panel"]: r
        for r in rows(source(G41, "summary.tsv"))
        if r["layer"] == "working" and r["policy"] == "split_deferred"
    }
    expected = defaultdict(dict)
    for item in rows(source(G41, "paths.tsv")):
        if item["layer"] == "working" and item["policy"] == "split":
            v = tuple(item[k] for k in EDGE_FIELDS)
            expected[item["panel"]][v[:3], v[3:6]] = dict(zip(EDGE_FIELDS, v, strict=True))
    f = G44 / "summary.tsv"
    ensure(
        next(r["sha256"] for r in rows(G44 / "manifest.tsv") if r["file"] == f.name)
        == check_file(f),
        "G44 summary digest",
    )
    options = {
        (r["panel"], r["family"]): r
        for r in rows(f)
        if r["layer"] == "working" and r["scope"] == "split"
    }
    return prior, expected, options


def describe(frame, hard, partial, baseline, base_unique):
    edges = edge_map(frame, hard)
    variables, groups = changes_for(frame, baseline, partial)
    unique = base_unique + sum(int(r["ways"] == 1) - int(r["old_ways"] == 1) for r in groups)
    counts = dict(
        demands=len(hard.requirements),
        conflicts=len(edges),
        feasible=int(hard.feasible),
        **plans(edges),
        deferred=len(partial.deferred),
        forced_in=len(partial.yes),
        forced_out=len(partial.no),
        open=len(frame.key) - len(partial.yes) - len(partial.no),
        unique=unique,
        newly_unique=unique - frame.base,
        variables_changed=len(variables),
        groups_changed=len(groups),
        unique_affected=sum(r["ways"] == 1 or r["old_ways"] == 1 for r in groups),
        direct_all=sum(x[:2] == y[:2] for x, y in edges),
    )
    ensure(
        counts["deferred"] == counts["vertices"]
        and hard.requirements == partial.requirements | partial.deferred,
        "different deferral endpoints",
    )
    focus = []
    for j, (node, block) in enumerate(TARGETS):
        i = frame.id[node, block]
        ends = [e for e in edges if any(t[:2] == (node, block) for t in e)]
        later = sum(
            any(
                f"{node}/{block}" in edges[p][col].split(",")
                for col in ("first_path", "second_path")
            )
            for p in edges
            if p not in ends
        )
        focus.append(
            dict(
                bit=j,
                node=node,
                block=block,
                flags=flags_at(hard.requirements, i),
                direct=int(((node, block, "in"), (node, block, "out")) in edges),
                incidents=len(ends),
                intermediate=later,
                deferred=flags_at(partial.deferred, i),
                status=status(partial, i),
            )
        )
    return counts, edges, variables, groups, focus


def run_panel(frame, panel, data, control, out):
    baseline, original, options = control
    terms = hard_requests(frame, panel)
    masks = demands(frame.d, frame, panel, terms, *data, out)
    local = tuple(frame.id[v] for v in TARGETS)
    cached = {}
    # Under the same G28 constraints the additional requests are all
    # literals. Equal sets of forced true/false variables therefore imply
    # every request in the other set. Compare the actual deltas, not counts.
    equivalence = {}
    for mask, window in schedule():
        tag = dict(panel=panel, mask=mask, window=window)
        targets = {local[j]: masks[j, window] for j in range(3) if mask >> j & 1}
        watched = {frame.key[i] for i in targets}
        change = replace(terms, targets)
        if change not in cached:
            hard, partial = shifted(frame, terms, change)
            if not mask:
                main = partial
                unique = sum(frame.bounds(n, partial)[2] == 1 for n in frame.nodes)
            cached[change] = describe(frame, hard, partial, main, unique)
        facts, edges, variables, groups, focus = cached[change]
        signature = tuple((v["node"], v["block"], v["after"]) for v in variables)
        family = equivalence.setdefault(signature, f"{mask}/{window}")
        if not mask:
            initial = edges
            ensure(
                initial == original[panel]
                and all(
                    str(facts[k]) == baseline[panel][k]
                    for k in ("forced_in", "forced_out", "open", "unique", "newly_unique")
                ),
                "different G41 result",
            )
            ensure(
                all(facts[k] == int(options[panel, k]["plans"]) for k in ("maximal", "maximum"))
                and facts["demands"] - facts["min_removed"]
                == int(options[panel, "maximum"]["max_retained"]),
                "changed G44",
            )
        lost, added = change
        out["actions"].extend(
            tag | dict(node=n, block=b, action=a, change=word)
            for subset, word in ((lost, "removed"), (added, "added"))
            for n, b, a in sorted(map(frame.literals, subset))
        )
        if not added:
            absent = {frame.literals(t) for t in lost}
            induced = {e: r for e, r in initial.items() if absent.isdisjoint(e)}
            ensure(induced == edges, "deletion was not an induced subgraph")
        free = 0
        for pair in sorted(initial.keys() | edges.keys()):
            event = "lost" if pair not in edges else "gained" if pair not in initial else "same"
            external = not any(s[:2] in watched for s in pair)
            if event != "lost" and external:
                free += 1
            out["edges"].append(
                tag | dict(change=event, outside=int(external)) | (edges.get(pair) or initial[pair])
            )
        out["cases.tsv"].append(
            tag
            | facts
            | dict(
                removed=len(lost),
                added=len(added),
                conflicts_lost=len(initial.keys() - edges.keys()),
                conflicts_added=len(edges.keys() - initial.keys()),
                outside=free,
                direct=sum(r["direct"] for r in focus),
                deferred_class=family,
            )
        )
        for name, parts in (("variables", variables), ("groups", groups), ("focus", focus)):
            out[name].extend(tag | r for r in parts)
    print(panel, "distinct interventions", len(cached), flush=True)


def calculate():
    d = Design()
    frame = Framework(d, "working")
    data = profiles(d)
    control = controls()
    out = defaultdict(list)
    for panel in PANELS:
        run_panel(frame, panel, data, control, out)
    cases = out.pop("cases.tsv")
    ensure(len(cases) == 174, "incomplete visibility cases")
    report = []
    for panel in PANELS:
        selected = [r for r in cases if r["panel"] == panel]
        m = min(r["conflicts"] for r in selected)
        report.append(
            dict(
                panel=panel,
                cases=len(selected),
                feasible=sum(r["feasible"] for r in selected),
                minimum=m,
                minimum_cases=sum(r["conflicts"] == m for r in selected),
                no_local_direct=sum(r["direct"] == 0 for r in selected),
                unresolved_without_local_direct=sum(
                    r["direct"] == 0 and not r["feasible"] for r in selected
                ),
                deferred_classes=len({r["deferred_class"] for r in selected}),
                hard_unique=",".join(
                    map(str, sorted({r["unique"] for r in selected if r["feasible"]}))
                ),
                deferred_unique=",".join(map(str, sorted({r["unique"] for r in selected}))),
            )
        )
    return dict(out) | {
        "cases.tsv": tsv(cases),
        "summary.tsv": tsv(report),
        "summary.json": dump(
            dict(version=VERSION, rows={k: len(v) for k, v in out.items()}, cases=len(cases))
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or OUTPUT, calculate(), not a.out))
