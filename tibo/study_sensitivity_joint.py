"""Post hoc intersection of G41 solution sets, preserving the original treatment-specific deferrals."""

from collections import defaultdict
from itertools import combinations

from .sensitivity_results import PANELS
from .validate import require


def locked(frame, result):
    """Fix a complete original group only when every optional block is already fixed."""
    certain = result.yes | result.no
    return {
        node: frozenset((i, "in" if i in result.yes else "out") for i in atoms)
        for node, atoms in frame.indices.items()
        if certain.issuperset(atoms)
    }


def satisfy(frame, truth, requirements):
    """Test a full assignment as a witness, including every sibling and predecessor constraint."""
    require(all((i in truth) == (s == "in") for i, s in requirements), "unmet panel demand")
    for i in truth:
        require(truth.issuperset(frame.closure.edges[i]), "missing implication")
        require(
            i not in frame.closure.mutex or len(frame.closure.mutex[i] & truth) == 1,
            "sibling collision",
        )


def bitsets(frame, records):
    """Condition on a feasible union. Any subset inherits that witness.

    A positive closure is a union of single-literal closures. Exclusions also
    propagate from individual negative requests and positive sibling choices.
    Hence every variable forced by a subset was forced by at least one of its
    panels. This need not hold for all variables of one node in a single panel.
    """
    bits = defaultdict(int)
    demands = defaultdict(int)
    for j, panel in enumerate(PANELS):
        result = records[panel]
        for i in result.yes | result.no:
            bits[i] |= 1 << j
        for lit in result.requirements:
            demands[lit] |= 1 << j
    return bits, demands


def subsets(frame, records, tag, combined):
    bits, demand = bitsets(frame, records)
    from collections import Counter

    counts = Counter(bits.values())
    requests = Counter(demand.values())
    profiles = Counter(tuple({bits[i] for i in atoms}) for atoms in frame.indices.values())
    union = locked(frame, combined)
    for mask in range(1, 1 << len(PANELS)):
        selection = [p for i, p in enumerate(PANELS) if mask & (1 << i)]
        required = sum(n for k, n in requests.items() if k & mask)
        fixed = sum(n for k, n in counts.items() if k & mask)
        unique = sum(n for tags, n in profiles.items() if all(k & mask for k in tags))
        yield dict(
            tag,
            mask=mask,
            size=len(selection),
            panels=",".join(selection),
            requests=required,
            forced=fixed,
            new_unique=unique,
            all_requests=int(required == len(combined.requirements)),
            all_variables=int(fixed == len(combined.yes) + len(combined.no)),
            all_unique=int(unique == len(union)),
        )


def pairwise(frame, records, fixed, tag):
    """Check both directions separately. Each panel's deferrals have already been applied."""
    for a, b in combinations(PANELS, 2):
        r, s = records[a], records[b]
        row = dict(
            tag, first=a, second=b, first_feasible=int(r.feasible), second_feasible=int(s.feasible)
        )
        fields = dict(
            first_with_second_groups="", second_with_first_groups="", simultaneous="", requests=""
        )
        if r.feasible and s.feasible:
            u = r.requirements | s.requirements
            fields = dict(
                first_with_second_groups=int(
                    frame.closure.solve(r.requirements | fixed[b]).feasible
                ),
                second_with_first_groups=int(
                    frame.closure.solve(s.requirements | fixed[a]).feasible
                ),
                simultaneous=int(frame.closure.solve(u).feasible),
                requests=len(u),
            )
        yield dict(row, **fields)


def residual(frame, records, tag, items, combined):
    """Which block choices remain open in a smallest subset reproducing all unique groups?"""
    options = [r for r in items if r["all_unique"]]
    size = min(r["size"] for r in options)
    for subset in options:
        if subset["size"] != size:
            continue
        selected = subset["panels"].split(",")
        terms = frozenset.union(*(records[p].requirements for p in selected))
        small = frame.closure.solve(terms)
        require(
            small.feasible and locked(frame, small) == locked(frame, combined),
            "subset changed a unique membership",
        )
        delta = (combined.yes | combined.no) - (small.yes | small.no)
        for i in sorted(delta):
            node, block = frame.key[i]
            direction = "in" if i in combined.yes else "out"
            item = dict(
                tag,
                mask=subset["mask"],
                node=node,
                block=block,
                action=direction,
                forced=",".join(p for p in PANELS if i in records[p].yes or i in records[p].no),
            )
            base = frame.d.core(node)
            for label, state in (("subset", small), ("joint", combined)):
                low, high, n = frame.bounds(node, state)
                item[label + "_ways"] = n
                item[label + "_low"] = frame.d.group(base | low)
                item[label + "_high"] = frame.d.group(base | high)
            require(
                item["subset_ways"] > item["joint_ways"] > 1, "residual outside a multiple target"
            )
            yield item


def derive(frame, policy, records, out):
    """Check one layer and strategy. Never infer a result for the inconsistent working split."""
    tag = dict(layer=frame.layer, policy=policy)
    available = {p: r for p, r in records.items() if r.feasible}
    unique = {p: locked(frame, r) for p, r in available.items()}
    fixed = {p: set().union(*groups.values()) for p, groups in unique.items()}
    out["compatibility"].extend(pairwise(frame, records, fixed, tag))
    row = dict(
        tag,
        feasible_panels=len(available),
        locked=frame.base,
        all_compatible="",
        requests="",
        in_blocks="",
        out_blocks="",
        open_blocks="",
        all_unique="",
        any_unique="",
        joint_unique="",
        only_joint="",
    )
    if len(available) != len(PANELS):
        out["joint"].append(row)
        return
    pooled = frozenset.union(*(r.requirements for r in records.values()))
    combined = frame.closure.solve(pooled)
    require(combined.feasible, "six-way conflict: inspect provenance before computing endpoints")
    require(
        combined.yes == frozenset.union(*(r.yes for r in available.values()))
        and combined.no == frozenset.union(*(r.no for r in available.values())),
        "unexpected cross-panel implication",
    )
    for p, r in records.items():
        satisfy(frame, combined.yes, r.requirements | fixed[p])
    shared = set.intersection(*(set(v) for v in unique.values()))
    seen = set.union(*(set(v) for v in unique.values()))
    union = locked(frame, combined)
    require(
        seen <= union.keys() and all(len({unique[p][k] for p in PANELS}) == 1 for k in shared),
        "inconsistent unique memberships",
    )
    row.update(
        all_compatible=1,
        requests=len(pooled),
        in_blocks=len(combined.yes),
        out_blocks=len(combined.no),
        open_blocks=len(frame.id) - len(combined.yes) - len(combined.no),
        all_unique=len(shared),
        any_unique=len(seen),
        joint_unique=len(union),
        only_joint=len(union.keys() - seen),
    )
    out["joint"].append(row)
    items = list(subsets(frame, records, tag, combined))
    out["subsets"].extend(items)
    out["residual"].extend(residual(frame, records, tag, items, combined))
    for i in sorted(combined.yes):
        node, block = frame.key[i]
        out["positive"].append(
            dict(
                tag,
                node=node,
                block=block,
                required=",".join(p for p in PANELS if (i, "in") in records[p].requirements),
                forced=",".join(p for p in PANELS if i in records[p].yes),
            )
        )
    for node in sorted(frame.indices):
        lower, upper, ways = frame.bounds(node, combined)
        base = frame.d.core(node)
        low, high = frame.d.group(base | lower), frame.d.group(base | upper)
        require((node in union) == (ways == 1) == (low == high), "joint node range")
        out["bounds"].append(
            dict(
                tag,
                node=node,
                target=frame.nodes[node].target,
                low=low,
                high=high,
                min_units=len(base) + len(lower),
                max_units=len(base) + len(upper),
                ways=ways,
                unique_in=",".join(p for p in PANELS if node in unique[p]),
            )
        )
