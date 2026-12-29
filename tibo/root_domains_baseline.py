"""Post hoc G52 count before adding any G40/G41 demands.

G28 order within a two-stage target requires either the later stage
to be empty or the earlier one to be complete. Count the union by
inclusion-exclusion, and separately enumerate weighted owner path patterns.
"""

from collections import Counter
from itertools import product
from math import prod

from .boundary_input import FOCUS
from .root_domains_compare import amount
from .root_domains_results import joined
from .systematics import ensure


def cut(g):
    """The strict descendants of the focal root form a separate constraint component."""
    f = g.frame
    edges = f.closure.edges
    pairs = f.closure.mutex
    interior = g.local
    cross = sum((i in interior) != (j in interior) for i, to in enumerate(edges) for j in to)
    shared = sum((i in interior) != (j in interior) for i, to in pairs.items() for j in to)
    ensure(not cross and not shared, "nonlocal constraint on a descendant")
    ensure(
        all(f.nodes[k].high <= g.root.low for k in g.parent if k != FOCUS),
        "extra block has a deeper position",
    )
    ensure(
        len([v for v in g.root.bands if v]) == 1 and g.root.ways == 1 << len(g.root_ids),
        "dependent root choices",
    )
    ensure(
        all(g.d.blocks[b] <= g.root.optional for b in {f.key[i][1] for i in g.root_ids}),
        "split root block",
    )
    return cross, shared


def structures(g):
    assigned = {b: set(v) for b, v in g.fixed.items()}
    allowed = {b: set(v) for b, v in g.fixed.items()}
    for i in g.local:
        n, b = g.frame.key[i]
        allowed[b].add(n)
    result = {}
    for b in sorted(g.core):
        nodes = {n for n in g.parent if assigned[b] <= g.path[n] <= allowed[b]}
        ensure(
            nodes
            and set.union(*(set(g.path[k]) for k in nodes)) == allowed[b]
            and set.intersection(*(set(g.path[k]) for k in nodes)) == assigned[b],
            "unreachable path type",
        )
        result[b] = frozenset(nodes)
    return result


def clauses(g, tag, out):
    restrictions = {}
    for node in g.parent:
        if node == FOCUS:
            continue
        stages = tuple(v for v in g.frame.nodes[node].bands if v)
        if len(stages) < 2:
            continue
        ensure(len(stages) == 2, "more than two nonempty stages")
        restrictions[node] = stages
        out["stages"].append(dict(tag, node=node, early=joined(stages[0]), late=joined(stages[1])))
    return restrictions


def inclusion_exclusion(g, tag, owners, constraints, out):
    signed = 0
    for selections in product(("E", "F", "B"), repeat=len(constraints)):
        remaining = dict(owners)
        for mode, (node, (a, b)) in zip(selections, constraints.items(), strict=True):
            if mode in ("E", "B"):
                for t in b:
                    remaining[t] = frozenset(k for k in remaining[t] if node not in g.path[k])
            if mode in ("F", "B"):
                for t in a:
                    remaining[t] = frozenset(k for k in remaining[t] if node in g.path[k])
        size = amount(remaining)
        sign = (-1) ** selections.count("B")
        signed += size * sign
        out["terms"].append(
            dict(
                tag,
                mode="".join(selections),
                nodes=",".join(constraints),
                sign=sign,
                placements=size,
            )
        )
    return signed


def exact(g, owners, constraints):
    """Each block contributes a weight per distinct vector of stage-node memberships."""
    selected = set().union(*(a | b for a, b in constraints.values()))
    masks = {
        b: Counter(frozenset(g.path[k] & constraints.keys()) for k in owners[b])
        for b in sorted(selected)
    }
    unchanged = prod(len(v) for k, v in owners.items() if k not in selected)
    exact = 0
    reviewed = 0
    admitted = 0
    for points in product(*masks.values()):
        trace = dict(zip(masks, points, strict=True))
        reviewed += 1
        if all(
            not any(n in trace[t] for t in b) or all(n in trace[t] for t in a)
            for n, (a, b) in constraints.items()
        ):
            exact += prod(masks[t][v] for t, v in trace.items())
            admitted += 1
    return exact * unchanged, reviewed, admitted


def baseline(g, out):
    tag = dict(layer=g.frame.layer)
    edges, siblings = cut(g)
    owners = structures(g)
    constraints = clauses(g, tag, out)
    first = inclusion_exclusion(g, tag, owners, constraints, out)
    second, checked, valid = exact(g, owners, constraints)
    ensure(first == second and 0 < first <= amount(owners), "ordered placement total disagrees")
    for b, v in owners.items():
        out["baseline_owners"].append(
            dict(tag, block=b, units=joined(g.d.blocks[b]), n=len(v), owners=joined(v))
        )
    for i in sorted(g.root_ids):
        block = g.frame.key[i][1]
        out["root_options"].append(
            dict(tag, block=block, units=joined(g.d.blocks[block]), owners=FOCUS)
        )
    out["baseline"].append(
        dict(
            tag,
            variables=len(g.local),
            root_blocks=len(g.root_ids),
            root_sets=g.root.ways,
            uncoupled=amount(owners),
            placements=first,
            all_layouts=g.root.ways * first,
            targets=len(g.parent),
            ordered=len(constraints),
            cross_edges=edges,
            cross_siblings=siblings,
            patterns=checked,
            valid_patterns=valid,
        )
    )
    return first
