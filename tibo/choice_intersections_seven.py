"""G56 follow-up after finding exactly one whole-only partner per split tuple."""

from collections import defaultdict

from .boundary_input import FOCUS
from .boundary_results import projection
from .choice_intersections_domains import summarize
from .choice_intersections_members import compare, identity, signature
from .root_domains_compare import amount, overlap
from .root_domains_space import Conditional
from .systematics import ensure


def spaces(geom, state):
    model = Conditional(geom, state)
    result = {geom.identity(x.extra): x.locations for x in model.enumerate()}
    ensure(len(result) == model.ways, "duplicate root")
    return result


def compare_groups(frame, prior, full, joint, row, out):
    counts = defaultdict(int)
    totals = set()
    for k, (key, lo, _, hi, n) in joint.items():
        a, lower, b, upper, m = full[k]
        ensure(lower <= lo <= hi <= upper, "unattainable seven-panel boundary")
        six = prior[k][4] == 1
        wide = m == 1
        if n != 1:
            continue
        totals.add(k)
        category = "both" if six and wide else "six" if six else "whole" if wide else "only_joint"
        counts[category] += 1
        if category == "only_joint":
            out["additional"].append(
                dict(
                    layer=frame.layer,
                    plans=row["plans"],
                    node=k,
                    id=key,
                    six_low=prior[k][0],
                    six_high=prior[k][2],
                    whole_low=a,
                    whole_high=b,
                )
            )
    ensure(len(totals) == row["unique"] == sum(counts.values()), "seven-panel group count")
    row.update({k: counts[k] for k in ("both", "six", "whole", "only_joint")})


def seven(plans, geom, original, pooled, data, out):
    frame = plans.frame
    layer = frame.layer
    cases = {r["plans"]: r for r in out["whole"] if r["layer"] == layer}
    wide, fixed, pieces, _ = data
    local = defaultdict(list)
    root = geom.identity(())
    domains = []
    for item, ids in pooled:
        tag = dict(layer=layer, plans=item["plans"])
        match = cases[item["plans"]]
        ensure(match["compatible"] == 1, "unique-partner follow-up no longer applies")
        options = tuple(map(int, match["example"].split(",")))
        full = fixed.union(*(pieces[k][v].kept for k, v in zip(pieces, options, strict=True)))
        split = plans.retained(ids)
        baseline = frame.closure.solve(split)
        full_only = frame.closure.solve(full)
        state = frame.closure.solve(split | full)
        ensure(
            baseline.feasible
            and full_only.feasible
            and state.feasible
            and state.yes == baseline.yes | full_only.yes
            and state.no == baseline.no | full_only.no
            and signature(sorted(frame.key[i] for i in state.yes)) == match["example_sha256"],
            "seven-way witness or implication disagreement",
        )
        prior = projection(frame, baseline)
        ensure(
            all(item[k] == v for k, v in identity(frame, baseline, prior).items()),
            "wrong split assignment",
        )
        row, joint = compare(
            frame,
            state,
            baseline,
            prior,
            tag,
            local,
            (wide | plans.union) - state.requirements,
            match["both_maximum"],
        )
        row.update(split_maximum=item["maximum"], choices=match["example"])
        compare_groups(frame, prior, projection(frame, full_only), joint, row, local)
        lo, hi, n = frame.bounds(FOCUS, state)
        ensure(lo == geom.root.low, "362 baseline cannot be retained")
        full_roots = spaces(geom, full_only)
        six_roots = spaces(geom, baseline)
        seven_roots = spaces(geom, state)
        ensure(
            len(seven_roots) == n and set(seven_roots) == six_roots.keys() & full_roots.keys(),
            "joint root filtering",
        )
        for key, locs in sorted(seven_roots.items()):
            a = six_roots[key]
            b = full_roots[key]
            ensure(locs == overlap([a, b]), "lost position under joint extension")
            local["overlap"].append(
                dict(
                    tag,
                    id=key,
                    six=amount(a),
                    whole=amount(b),
                    placements=amount(locs),
                    lost=amount(a) - amount(locs),
                    changed=",".join(sorted(k for k in a if a[k] != locs[k])),
                )
            )
        row.update(roots=n, placements=amount(seven_roots[root]))
        domains.append((row, seven_roots))
        out["seven"].append(row)
    summarize(geom, original, domains, local)
    for key, table in local.items():
        out["seven_" + key].extend(table)
