"""Additional structure-only question: reattach the last optional unit in the joint projection."""

from .boundary_input import FOCUS
from .study_followup_decisions import agrees
from .study_sensitivity_joint import satisfy
from .validate import require


def grafts(files, frame, tag, space, common, lower, out):
    design = frame.d
    lo, hi, n = frame.bounds(FOCUS, common)
    core = design.core(FOCUS)
    (earlier,) = (
        r
        for r in files.read("g41.bounds")
        if r["node"] == FOCUS and r["layer"] == frame.layer and r["policy"] == tag["policy"]
    )
    agrees(
        earlier,
        low=design.group(core | lo),
        high=design.group(core | hi),
        ways=n,
        min_units=len(core | lo),
        max_units=len(core | hi),
    )
    (unit,) = hi - lo
    block = design.block[unit]
    require(
        design.blocks[block] == {unit}
        and n == 2
        and len(core | lo) == 362
        and len(core | hi) == 363,
        "root upper bound is not a singleton addition",
    )
    terms = {(i, "in" if frame.key[i][1] == block else "out") for i in frame.indices[FOCUS]}
    upper = frame.closure.solve(common.requirements | terms)
    require(
        upper.feasible and frame.bounds(FOCUS, upper) == (hi, hi, 1), "infeasible root upper bound"
    )
    parent = space.parent
    path = {"": set()}
    mandatory = set()
    possible = set()
    candidates = {}
    for node, p in parent.items():
        path[node] = path[p] | {node}
        a, b, _ = frame.bounds(node, upper)
        if unit in a:
            mandatory.add(node)
        if unit in b:
            possible.add(node)
        if (node, block) in frame.id:
            candidates[node] = frame.id[node, block]
    owners = [k for k in parent if mandatory <= path[k] <= possible]
    require(
        owners and possible == set.union(*(path[k] for k in owners)),
        "empty or unreachable extension domain",
    )
    total = 0
    outside = set()
    # A feasible placement must choose exactly the ancestor path of its deepest owner.
    # Fix that entire path before checking projections, never just the root bit.
    for node in owners:
        exact = {(i, "in" if k in path[node] else "out") for k, i in candidates.items()}
        state = frame.closure.solve(upper.requirements | exact)
        require(state.feasible, "candidate owner needs incompatible external choices")
        satisfy(frame, state.yes, state.requirements)
        local_free = set()
        for k in parent:
            a, b, ways = frame.bounds(k, state)
            base, top, before = frame.bounds(k, lower)
            change = {unit} if k in path[node] else set()
            require(
                (a, b, ways) == (base | change, top | change, before),
                "projected domain changed after graft",
            )
            local_free.update(
                i for i in frame.indices[k] if i not in state.yes and i not in state.no
            )
        original_free = {
            i for k in parent for i in frame.indices[k] if i not in lower.yes and i not in lower.no
        }
        require(local_free == original_free, "changed projected variables")
        # The old local graph is unchanged. The full assignment with all free
        # variables false is valid, and every positive extension of a free
        # local variable stays in this set or uses an already forced truth.
        for i in local_free:
            require(
                frame.closure.implied[i] <= local_free | state.yes, "external positive prerequisite"
            )
            require(
                not (frame.closure.mutex.get(i, set()) & state.yes), "external sibling collision"
            )
        exterior = frozenset(i for i in state.yes if frame.key[i][0] not in parent)
        outside.add(exterior)
        total += space.count
        out["grafts"].append(
            dict(
                tag,
                node=node,
                block=block,
                unit=unit,
                depth=len(path[node]) - 1,
                placements=space.count,
                projected=space.count,
                free=len(local_free),
                external_in=len(exterior),
            )
        )
    require(len(outside) == 1, "different graft locations need separate outside assignments")
    base_exterior = {i for i in lower.yes if frame.key[i][0] not in parent}
    external = next(iter(outside))
    changes = sorted(frame.key[i] for i in external - base_exterior)
    require(base_exterior <= external, "outside lower assignments incompatible")
    # A shared outside assignment is possible if these extra forced positives
    # can be retained when the root singleton returns to 'out'. Check the
    # entire lower assignment, including all its original local choices.
    witness = lower.yes | external
    satisfy(frame, witness, lower.requirements)
    for i in original_free:
        require(
            not (frame.closure.mutex.get(i, set()) & witness),
            "lower layout collides with new exterior",
        )
    out["extension"].append(
        dict(
            tag,
            low=earlier["low"],
            high=earlier["high"],
            block=block,
            unit=unit,
            low_units=len(core | lo),
            high_units=len(core | hi),
            low_records=sum(len(design.records[u]) for u in core | lo),
            high_records=sum(len(design.records[u]) for u in core | hi),
            owners=len(owners),
            low_placements=space.count,
            high_placements=total,
            projected=space.count,
            extensions_each=len(owners),
            outside_minimum_same=int(base_exterior == external),
            outside_common=1,
            extra_outside_in=",".join(n + "/" + b for n, b in changes),
        )
    )
