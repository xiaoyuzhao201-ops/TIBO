"""Post hoc G56 control. Add a maximal G40 whole-only selection to a fixed six-panel tuple."""

from collections import Counter, defaultdict
from math import prod

from .boundary_logic import requirements
from .choice_intersections_input import Option, archived, describe, maximal, parse
from .choice_intersections_members import signature
from .root_domains import witness
from .root_domains_compare import support
from .sensitivity_results import block_source
from .systematics import ensure


def verify_component(component, graph):
    pending = {min(component)}
    seen = set()
    while pending:
        x = pending.pop()
        seen.add(x)
        pending.update(graph[x] - seen)
    ensure(component == seen, "G44 disconnected or merged component")


def components(frame, raw, graph):
    """Recover original G44 component labels. Count maxima before the new restriction."""
    pieces = defaultdict(list)
    for r in archived("components.tsv.gz"):
        if r["layer"] != frame.layer or r["panel"] != "g40" or r["scope"] != "all":
            continue
        kept = parse(frame, r["retained"])
        dropped = parse(frame, r["dropped"])
        ensure(len(kept) == int(r["size"]) and not (kept & dropped), "G44 choice terms")
        pieces[int(r["component"])].append(
            Option("g40", int(r["choice"]), kept, dropped, bool(int(r["maximum"])), "")
        )
    covered = set()
    ensure(set(pieces) == set(range(len(pieces))), "missing component")
    for k, options in sorted(pieces.items()):
        options.sort(key=lambda x: x.plan)
        vertices = options[0].kept | options[0].dropped
        ensure(covered.isdisjoint(vertices) and vertices <= raw, "component overlaps another part")
        ensure([x.plan for x in options] == list(range(len(options))), "choice indexing")
        verify_component(vertices, graph)
        maximal(options, vertices, graph)
        covered.update(vertices)
    ensure(covered == set(graph), "missing G44 component term")
    fixed = raw - covered
    for r in archived("summary.tsv"):
        if r["panel"] == "g40" and r["layer"] == frame.layer and r["scope"] == "all":
            widths = [
                [len(x.kept) for x in part if r["family"] == "maximal" or x.maximum]
                for part in pieces.values()
            ]
            ensure(
                (
                    prod(map(len, widths)),
                    len(fixed) + sum(map(min, widths)),
                    len(fixed) + sum(map(max, widths)),
                )
                == tuple(int(r[k]) for k in ("plans", "min_retained", "max_retained")),
                "G44 totals",
            )
    return fixed, dict(sorted(pieces.items()))


def compiled(plans, out):
    frame = plans.frame
    wide = frozenset(frame.demands(requirements(block_source("g40"))[frame.layer])["all"])
    ensure(plans.raw["g40"] <= wide, "unexpected whole-only policy")
    all_pairs = frame.closure.clash(plans.union | wide)
    local = defaultdict(set)
    adjacency = defaultdict(set)
    for (a, b), (cause, left, right) in sorted(all_pairs.items()):
        adjacency[a].add(b)
        adjacency[b].add(a)
        both = a in wide and b in wide
        if both:
            local[a].add(b)
            local[b].add(a)
        out["whole_edges"].append(
            dict(
                layer=frame.layer,
                first=describe(frame, a),
                second=describe(frame, b),
                kind=cause,
                split=int(a in plans.union and b in plans.union),
                whole=int(both),
                sources_a=plans.origins(a),
                sources_b=plans.origins(b),
                first_whole=int(a in wide),
                second_whole=int(b in wide),
                path_a=",".join("/".join(frame.key[k]) for k in frame.closure.path(a[0], left)),
                path_b=",".join("/".join(frame.key[k]) for k in frame.closure.path(b[0], right)),
            )
        )
    fixed, pieces = components(frame, wide, local)
    return wide, fixed, pieces, adjacency


def filter_choices(fixed, pieces, adjacency, given):
    """Each rejection has a direct witness, even if a separate conflict already ruled out the case."""
    blocked = {v: min(neighbors & given) for v, neighbors in adjacency.items() if neighbors & given}

    def obstruction(terms):
        hits = blocked.keys() & terms
        if not hits:
            return None
        a = min(hits)
        return a, blocked[a]

    denied = {(k, x.plan): obstruction(x.kept) for k, options in pieces.items() for x in options}
    allowed = {
        k: frozenset(x.plan for x in options if not denied[k, x.plan])
        for k, options in pieces.items()
    }
    return obstruction(fixed), denied, allowed


def histogram(fixed_size, pieces, allowed):
    totals = Counter({fixed_size: 1})
    for k, options in pieces.items():
        after = Counter()
        for i in allowed[k]:
            for count, n in totals.items():
                after[count + len(options[i].kept)] += n
        totals = after
    return totals


def multiplicity(total, boxes):
    """Count a whole-only solution exactly once, classified by its possible six-panel partners."""
    hits = support(boxes) if boxes else {}
    counts = Counter({0: total - sum(hits.values())})
    for mask, n in hits.items():
        counts[mask.bit_count()] += n
    ensure(counts[0] >= 0 and sum(counts.values()) == total, "whole support overflow")
    return counts


def example(frame, active, fixed, pieces, allowed, tag, out):
    choices = [min(allowed[k]) for k in pieces]
    required = fixed.union(*(pieces[k][i].kept for k, i in zip(pieces, choices, strict=True)))
    state = frame.closure.solve(required | active)
    ensure(state.feasible, "whole-only extension failed")
    witness(frame, state, state.yes)
    positive = sorted(frame.key[i] for i in state.yes)
    for n, b in positive:
        out["whole_positive"].append(dict(tag, node=n, block=b))
    return dict(
        example=",".join(map(str, choices)),
        example_requests=len(state.requirements),
        example_positive=len(positive),
        example_sha256=signature(positive),
    )


def extra(plans, selected, out):
    frame = plans.frame
    layer = frame.layer
    wide, fixed, pieces, adjacency = compiled(plans, out)
    total = prod(map(len, pieces.values()))
    boxes = []
    for item, ids in selected:
        tag = dict(layer=layer, plans=item["plans"])
        active = plans.retained(ids)
        forced, denied, allowed = filter_choices(fixed, pieces, adjacency, active)

        def obstruction(pair):
            return dict(
                whole_atom=describe(frame, pair[0]) if pair else "",
                split_atom=describe(frame, pair[1]) if pair else "",
            )

        for k, options in pieces.items():
            for x in options:
                out["whole_choices"].append(
                    dict(
                        tag,
                        component=k,
                        choice=x.plan,
                        maximum=int(x.maximum),
                        size=len(x.kept),
                        local=int(x.plan in allowed[k]),
                        **obstruction(denied[k, x.plan]),
                    )
                )
        counts = Counter() if forced else histogram(len(fixed), pieces, allowed)
        n = sum(counts.values())
        maximum = (
            0
            if forced
            else prod(sum(options[j].maximum for j in allowed[k]) for k, options in pieces.items())
        )
        ensure(n == (0 if forced else amount_choices(allowed)) and maximum <= n, "product check")
        proof = dict(example="", example_requests="", example_positive="", example_sha256="")
        if n:
            boxes.append(allowed)
            proof = example(frame, active, fixed, pieces, allowed, tag, out)
        out["whole"].append(
            dict(
                tag,
                total=total,
                compatible=n,
                maximum=maximum,
                both_maximum=maximum * item["maximum"],
                min_retained=min(counts, default=""),
                max_retained=max(counts, default=""),
                requests=len(wide),
                fixed=len(fixed),
                components=len(pieces),
                **obstruction(forced),
                **proof,
            )
        )
        for retained, num in sorted(counts.items()):
            out["whole_hist"].append(dict(tag, retained=retained, compatible=num))
    distribution = multiplicity(total, boxes)
    ensure(
        sum(k * v for k, v in distribution.items())
        == sum(r["compatible"] for r in out["whole"] if r["layer"] == layer),
        "support multiplicity",
    )
    for k, n in sorted(distribution.items()):
        out["whole_coverage"].append(dict(layer=layer, matches=k, count=n))
    return wide, fixed, pieces, adjacency


def amount_choices(allowed):
    return prod(map(len, allowed.values()))
