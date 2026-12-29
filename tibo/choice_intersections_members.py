"""G56. Full-assignment witnesses and exact membership changes for joint plans."""

from collections import Counter
from hashlib import sha256

from .boundary_input import STUDY
from .boundary_results import projection, sibling_check, whole_tree
from .choice_intersections_input import describe
from .placement_input import STRATEGY
from .root_domains import witness
from .systematics import ensure, rows

PRIOR = STUDY / "tel_sensitivity"


def signature(items):
    h = sha256()
    for row in items:
        h.update(("\t".join(map(str, row)) + "\n").encode("ascii"))
    return h.hexdigest()


def identity(frame, state, groups):
    keys = ((n, b, frame.id[n, b]) for n, b in frame.order)
    variables = signature(
        (n, b, int(i not in state.no), int(i not in state.yes)) for n, b, i in keys
    )
    members = signature((k, v[0], v[2]) for k, v in sorted(groups.items()))
    return dict(variables_sha256=variables, members_sha256=members)


def counts(frame, state, groups):
    return dict(
        retained=len(state.requirements),
        unique=sum(v[4] == 1 for v in groups.values()),
        forced_in=len(state.yes),
        forced_out=len(state.no),
        open=len(frame.key) - len(state.yes) - len(state.no),
    )


def before(plans, out):
    frame = plans.frame
    layer = frame.layer
    state = plans.base
    policy = STRATEGY[layer]
    groups = projection(frame, state)
    totals = counts(frame, state, groups)
    (control,) = (
        r for r in rows(PRIOR / "joint.tsv") if r["layer"] == layer and r["policy"] == policy
    )
    ensure(
        int(control["locked"]) == frame.base
        and tuple(totals.values())
        == (
            int(control["requests"]),
            frame.base + int(control["joint_unique"]),
            int(control["in_blocks"]),
            int(control["out_blocks"]),
            int(control["open_blocks"]),
        ),
        "TEL 170 totals",
    )
    seen = set()
    for r in rows(PRIOR / "bounds.tsv.gz"):
        if r["layer"] == layer and r["policy"] == policy:
            k = r["node"]
            a, lo, b, hi, ways = groups[k]
            ensure(
                k not in seen
                and r["target"] == frame.nodes[k].target
                and (r["low"], r["high"]) == (a, b)
                and (int(r["min_units"]), int(r["max_units"]), int(r["ways"]))
                == (len(lo), len(hi), ways),
                "TEL 170 prior membership",
            )
            seen.add(k)
    ensure(
        seen == {n for n, atoms in frame.indices.items() if atoms}, "missing TEL 170 prior groups"
    )
    out["prior"].append(
        dict(
            layer=layer,
            policy=policy,
            locked=frame.base,
            **totals,
            **identity(frame, state, groups),
        )
    )
    return groups


def tree_digest(frame, groups):
    sibling_check(frame.d, frame.layer, groups)
    tree, _ = whole_tree(frame.d, frame.layer, groups)
    return sha256(tree.newick().encode("utf-8")).hexdigest()


def evaluate(plans, selected, prior, tag, out):
    frame = plans.frame
    active = plans.retained(selected)
    omitted = plans.union - active
    ensure(
        omitted == frozenset.union(*(r.dropped for r in selected))
        and all(any(other in active for other in plans.adjacency[v]) for v in omitted),
        "joint plan is not maximal in the pooled graph",
    )
    state = frame.closure.solve(active)
    result, _ = compare(
        frame, state, plans.base, prior, tag, out, omitted, all(r.maximum for r in selected)
    )
    return state, result


def compare(frame, state, base, prior, tag, out, omitted, maximum):
    active = state.requirements
    ensure(
        state.feasible
        and base.requirements <= active
        and base.yes <= state.yes
        and base.no <= state.no,
        "joint plan fails or relaxes a panel's prior solution",
    )
    witness(frame, state, state.yes)
    for i in sorted((state.yes - base.yes) | (state.no - base.no), key=frame.key.__getitem__):
        k, b = frame.key[i]
        out["delta"].append(dict(tag, node=k, block=b, action="in" if i in state.yes else "out"))
    bounds = projection(frame, state)
    totals = counts(frame, state, bounds)
    unique = {}
    minimum = {}
    changes = Counter()
    for k, (a, lo, b, hi, ways) in bounds.items():
        c, start, d, end, m = prior[k]
        ensure(start <= lo <= hi <= end and ways <= m, "joint plan widened membership")
        minimum[k] = a, lo
        if ways == 1:
            unique[k] = a, lo
            out["unique"].append(
                dict(
                    tag,
                    node=k,
                    id=a,
                    units=len(lo),
                    records=sum(len(frame.d.records[u]) for u in lo),
                    locked=int(frame.nodes[k].ways == 1),
                    prior=int(m == 1),
                )
            )
            if m > 1:
                changes["new"] += 1
        if lo != start or hi != end:
            changes["narrowed"] += 1
            out["bounds"].append(
                dict(tag, node=k, prior_low=c, low=a, prior_high=d, high=b, prior_ways=m, ways=ways)
            )
    ensure(len(unique) == totals["unique"], "unique count")
    additions = active - base.requirements
    result = dict(
        tag,
        maximum=int(maximum),
        **totals,
        **identity(frame, state, bounds),
        unique_tree_sha256=tree_digest(frame, unique),
        minimum_tree_sha256=tree_digest(frame, minimum),
        extra_retained=len(additions),
        extra_in=len(state.yes - base.yes),
        extra_out=len(state.no - base.no),
        extra_unique=changes["new"],
        narrowed=changes["narrowed"],
        dropped=",".join(sorted(describe(frame, r) for r in omitted)),
    )
    return result, bounds
