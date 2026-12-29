"""G44. Write or audit exact choices of mutually compatible G40/G41 requests."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from study.g40.constraints.audit import baseline, cross, requests
from study.g40.constraints.history import LAYERS, Universe, check, read
from study.g40.constraints.storage import Tables, destination, digest
from study.g41.constraints.audit import PANELS

from . import ROOT
from .conflict_choices import MAXIMAL, names
from .conflict_choices_focus import Focus
from .conflict_choices_layer import Case, analyze, first, marker, signature
from .conflict_choices_sources import sources

VERSION = "g20261227.44"
STUDY = ROOT / "study"
ARCHIVE = STUDY / "g44/results"
TAG = "panel layer scope "
FAMILY = TAG + "family "
REQUEST = "node block action "
SUMMARY = (
    FAMILY
    + "plans min_retained max_retained min_new_unique max_new_unique fixed_same fixed_changed some never"
)
SPLIT = "panel layer dropped maximum retained unique new_unique forced_in forced_out open variables_sha256 members_sha256"
FIELDS = {
    "cases.tsv": TAG
    + "source_sha256 demands conflicts components fixed_requests conflict_vertices locked deferred_unique deferred_new deferred_in deferred_out deferred_open variables affected_variables max_parts_per_variable groups affected_groups max_parts_per_group focus_targets focus_affected focus_blocks free_certificates unique_tree_sha256 minimum_tree_sha256",
    "summary.tsv": SUMMARY,
    "split.tsv": SPLIT,
    "edges.tsv.gz": TAG
    + REQUEST
    + "other_node other_block other_action cause meeting_node meeting_block",
    "components.tsv.gz": TAG + "component choice maximum size retained dropped",
    "reasons.tsv.gz": TAG
    + "component choice "
    + REQUEST
    + "blocked_by_node blocked_by_block blocked_by_action",
    "frequencies.tsv.gz": FAMILY + REQUEST + "retained dropped",
    "sources.tsv.gz": TAG
    + REQUEST
    + "question unit unit_triggered status source_panel record tip n vote n0 half0 n1 half1",
    "groups.tsv.gz": TAG
    + "node target locked focus deferred_low deferred_high permanent_free affected components blocks deferred requests",
    "delta.tsv.gz": TAG + "component choice node block state",
    "effects.tsv.gz": FAMILY + "node block forced_in forced_out free",
    "bounds.tsv.gz": FAMILY
    + "node unique_plans category intersection union unique_example nonunique_example",
    "histogram.tsv.gz": FAMILY
    + "retained forced_in forced_out open focus_extra_in focus_extra_out plans",
    "new_groups.tsv": FAMILY + "new_unique plans example",
    "witnesses.tsv.gz": FAMILY
    + "plan dropped retained unique new_unique forced_in forced_out open variables_sha256 members_sha256 minimum_tree_sha256",
    "cross.tsv": "panel scope same one_layer different_members crossing",
    "differences.tsv.gz": "panel scope kind working_node working_state working_id strict_node strict_state strict_id working_only both strict_only",
    "local.tsv.gz": FAMILY + "domain plans example dropped positions",
    "locations.tsv.gz": TAG
    + "domain block units deferred_n deferred_locations n locations",
    "plans.tsv.gz": "panel layer plan dropped domain",
}


def request_code(graph, k, b):
    x = (k, b, "in") in graph.demands
    y = (k, b, "out") in graph.demands
    return "B" if x and y else "I" if x else "O" if y else "-"


def graph_rows(tables, case, graph):
    part = case.partition
    for (x, y), proof in sorted(case.pairs.items()):
        tables["edges.tsv.gz"].append((*case.tag, *x, *y, *proof))
    graph.extend((case.tag, x) for x in part.neighbors)
    for j, c in enumerate(part.parts):
        for i, choice in enumerate(c.choices):
            prefix = (*case.tag, j, i)
            dropped = c.vertices - choice
            tables["components.tsv.gz"].append(
                (
                    *prefix,
                    int(len(choice) == c.largest),
                    len(choice),
                    names(choice),
                    names(dropped),
                )
            )
            for x in sorted(dropped):
                for y in sorted(part.neighbors[x] & choice):
                    tables["reasons.tsv.gz"].append((*prefix, *x, *y))
            for (k, b), v in sorted(case.delta[j, choice].items()):
                tables["delta.tsv.gz"].append((*prefix, k, b, v))


def tree_sha(nodes):
    return signature((k, *row) for k, row in sorted(nodes.items()))


def group_rows(tables, case, src):
    whole = case.whole
    frame = case.frame
    base = case.base
    parts = case.partition

    def count(k):
        return len(
            {i for b in case.changed.get(k, ()) for i, _, _ in case.causes[k, b]}
        )

    for k in case.groups:
        blocks = sorted(frame.choices[k])
        state = "".join(marker(frame, base, k, b) for b in blocks)
        flag = "".join(request_code(parts, k, b) for b in blocks)
        tables["groups.tsv.gz"].append(
            (
                *case.tag,
                k,
                frame.targets[k].key,
                int(k in case.locked),
                int(k in case.focus),
                whole.members(k, base.lower[k])[0],
                whole.members(k, base.upper[k])[0],
                case.free.get(k, ""),
                len(case.changed.get(k, ())),
                count(k),
                ",".join(blocks),
                state,
                flag,
            )
        )
    # The actual cases have a single residual free block as a certificate for
    # every nonunique group. Abort instead of inferring constancy if it fails.
    check(
        case.unaffected == frame.targets.keys() - case.free.keys(),
        "no global free-variable certificate",
    )
    unique, groups = whole.make(base.lower, base.upper, True)
    tree, _ = whole.make(base.lower, base.upper, False)
    check(groups.keys() == case.unaffected, "unique group mismatch")
    tables["cases.tsv"].append(
        (
            *case.tag,
            digest(src),
            len(parts.demands),
            len(case.pairs),
            len(parts.parts),
            len(parts.fixed),
            len(parts.neighbors),
            len(case.locked),
            *case.baseline,
            len(case.variables),
            len(case.causes),
            max((len({i for i, _, _ in v}) for v in case.causes.values()), default=0),
            len(case.groups),
            len(case.changed),
            max(map(count, case.changed), default=0),
            len(case.focus),
            len(case.focus & case.changed.keys()),
            ",".join(sorted({b for k, b in case.causes if k in case.focus})),
            len(case.free),
            tree_sha(unique),
            tree_sha(tree),
        )
    )
    return groups, whole.state(base)


def totals(res):
    """Convolve counts by components only after verifying disjoint variable effects."""
    case = res.case
    check(
        all(len({j for j, _, _ in rows}) == 1 for rows in case.causes.values()),
        "joint variable needs plan masks for counts",
    )
    plans = res.plans
    _, _, inside, outside, _ = case.baseline
    hist = Counter({(len(case.partition.fixed), inside, outside, 0, 0): 1})
    for j, options in enumerate(plans.options):
        local = Counter()
        for s in options:
            delta = case.delta[j, s]
            count = Counter(delta.values())
            focus = Counter(v for (k, _), v in delta.items() if k in case.focus)
            local[len(s), count["I"], count["O"], focus["I"], focus["O"]] += 1
        new = Counter()
        for x, n in hist.items():
            for y, m in local.items():
                new[tuple(a + b for a, b in zip(x, y))] += n * m
        hist = new
    check(
        sum(hist.values()) == plans.n
        and min(hist)[0] == plans.low
        and max(hist)[0] == plans.high,
        "histogram",
    )
    return hist


def family_rows(tables, res):
    case = res.case
    whole = case.whole
    plans = res.plans
    tables["summary.tsv"].append(res.summary())
    for x, mask in sorted(plans.includes.items()):
        n = mask.bit_count()
        tables["frequencies.tsv.gz"].append((*res.tag, *x, n, plans.n - n))
    for (k, b), counts in sorted(res.counts.items()):
        tables["effects.tsv.gz"].append((*res.tag, k, b, *counts))
    for k in sorted(case.changed):
        loc = res.groups[k]
        tables["bounds.tsv.gz"].append(
            (
                *res.tag,
                k,
                loc.count,
                loc.category,
                whole.members(k, loc.intersection)[0],
                whole.members(k, loc.union)[0],
                loc.witness,
                loc.counterexample,
            )
        )
    check(
        set(res.stats) <= {"fixed_same", "never"}
        and res.stats["fixed_same"] == case.baseline[0],
        "unique membership changed",
    )
    hist = totals(res)
    for (kept, yes, no, local_in, local_out), n in sorted(hist.items()):
        tables["histogram.tsv.gz"].append(
            (
                *res.tag,
                kept,
                yes,
                no,
                len(case.variables) - yes - no,
                local_in,
                local_out,
                n,
            )
        )
    for added, mask in sorted(res.gains.items()):
        tables["new_groups.tsv"].append(
            (*res.tag, added, mask.bit_count(), first(mask))
        )
    return hist


def local_rows(tables, res, focus, stored):
    case = res.case
    tag = case.tag
    mapping = {}
    for code, mask, plan, dropped, total, located in focus.classes(res):
        tables["local.tsv.gz"].append(
            (*res.tag, code, mask.bit_count(), plan, dropped, total)
        )
        check(stored.setdefault(code, located) == located, "location collision")
        if res.family == MAXIMAL:
            for b, values in located.items():
                before = focus.initial[b]
                units = sorted(case.whole.u.blocks[b])
                tables["locations.tsv.gz"].append(
                    (
                        *tag,
                        code,
                        b,
                        ",".join(units),
                        len(before),
                        ",".join(before),
                        len(values),
                        ",".join(values),
                    )
                )
        if tag[2] == "split":
            for i in range(res.plans.n):
                if mask >> i & 1:
                    check(i not in mapping, "duplicate local class")
                    mapping[i] = code
    return mapping


def witnesses(tables, res):
    """At least one simultaneous lower-bound reconstruction per reported class."""
    case = res.case
    plans = res.plans
    for i in sorted({0, plans.n - 1, *[first(mask) for mask in res.gains.values()]}):
        actual = case.realize(plans, i, resolve=True)
        tree, assigned = case.whole.make(actual.lower, actual.upper, False)
        check(assigned.keys() == case.frame.targets.keys(), "incomplete tree")
        row = case.exchange(plans, i)
        tables["witnesses.tsv.gz"].append(
            (*res.tag, i, row[2], *row[4:], tree_sha(tree))
        )


def solve(tables, case, source, graph, resolve):
    graph_rows(tables, case, graph)
    deferred = group_rows(tables, case, source)
    focus = Focus(case)
    stored = {}
    for res in analyze(case):
        print(*res.summary(), flush=True)
        hist = family_rows(tables, res)
        mapping = local_rows(tables, res, focus, stored)
        witnesses(tables, res)
        if res.family == MAXIMAL and case.tag[2] == "split":
            seen = Counter()
            for i in range(res.plans.n):
                row = case.exchange(res.plans, i, resolve=resolve)
                check(row[5:7] == case.baseline[:2], "split plan changed uniqueness")
                seen[row[4], row[7], row[8]] += 1
                tables["split.tsv"].append(row)
                tables["plans.tsv.gz"].append((*case.tag[:2], i, row[2], mapping[i]))
            derived = Counter()
            for key, n in hist.items():
                derived[key[:3]] += n
            check(seen == derived, "plan histogram mismatch")
    return deferred


def compare(tables, folder):
    for name in ("split.tsv", "summary.tsv"):
        expected = [tuple(r.values()) for r in read(folder / name)]
        actual = [tuple(map(str, r)) for r in tables[name]]
        check(Counter(expected) == Counter(actual), ("independent mismatch", name))
        print(name, len(actual), "independent rows identical", flush=True)


def run(study=STUDY, output=None, independent=None, resolve=False):
    destination(output)
    files = Tables(ARCHIVE, output)
    u = Universe(study)
    models = {layer: baseline(u, layer)[0] for layer in LAYERS}
    graph = []
    tables = defaultdict(list)
    for panel in PANELS:
        source = (
            study / "g40/scores/blocks.tsv.gz"
            if panel == "g40"
            else study / f"g41/scores/{panel}.blocks.tsv.gz"
        )
        shared = {}
        flags = {
            layer: requests(source, layer, whole.frame, shared)
            for layer, whole in models.items()
        }
        for scope in ("split", "all") if panel == "g40" else ("split",):
            both = []
            for layer, whole in models.items():
                case = Case(whole, panel, layer, scope, flags[layer][scope])
                both.append(solve(tables, case, source, graph, resolve))
                whole.cache.clear()
                del case
            tally = Counter()
            for row in cross(scope, *both):
                tables["differences.tsv.gz"].append((panel, *row))
                tally[row[1]] += 1
            common = (
                len(both[0][0].keys() & both[1][0].keys()) - tally["different_members"]
            )
            tables["cross.tsv"].append(
                (
                    panel,
                    scope,
                    common,
                    tally["one_layer"],
                    tally["different_members"],
                    tally["crossing"],
                )
            )
    tables["sources.tsv.gz"].extend(sources(u, graph))
    if independent:
        compare(tables, independent)
    for name, header in FIELDS.items():
        files.table(name, header, tables.pop(name, []))
    check(not tables, "unused output")
    files.table("manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=STUDY)
    p.add_argument(
        "--out",
        type=Path,
        help="Generate in a fresh directory instead of checking archived tables",
    )
    p.add_argument(
        "--independent",
        type=Path,
        help="Compare the other solver's split.tsv and summary.tsv",
    )
    p.add_argument(
        "--resolve",
        action="store_true",
        help="Also run the whole solver from scratch on every split plan",
    )
    args = p.parse_args()
    run(args.study, args.out, args.independent, args.resolve)
