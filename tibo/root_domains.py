"""G52. All admissible root memberships and their exact G29 projections."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from .benchmark import deliver
from .boundary_input import FOCUS, Design
from .placement_input import STRATEGY
from .root_domains_baseline import baseline
from .root_domains_compare import amount, overlap, support
from .root_domains_input import CATALOG, VERSION, check_backbone, expected, selected
from .root_domains_results import joined, roots
from .root_domains_space import Conditional, Frame
from .sensitivity_results import PANELS
from .systematics import dump, ensure


def witness(frame, state, truth):
    graph = frame.closure
    ensure(
        all((i in truth) == (action == "in") for i, action in state.requirements),
        "unfulfilled direct requirement",
    )
    for i in truth:
        ensure(truth.issuperset(graph.edges[i]), "positive implication is missing")
        if i in graph.mutex:
            ensure(len(graph.mutex[i] & truth) == 1, "sibling collision")


def exterior(model, tag, out):
    """A single exterior assignment supports the lower, upper and every intervening root.

    The strict descendant graph has already been checked to be a separate
    component. Every varying atom here is a root atom. Any positive
    implication from the selected exterior already holds at the root minimum.
    Root positives have their own prerequisites even when the others are
    absent, and no sibling conflict occurs even at the maximum.
    """
    state = model.base
    frame = model.frame
    g = model.g
    upper = model.specialize(model.extra)
    minimum = state.yes | upper.outside
    maximum = minimum | model.free
    witness(frame, state, minimum)
    witness(frame, state, maximum)
    ensure(
        all(minimum.issuperset(frame.closure.edges[i]) for i in model.free),
        "root choices still depend on each other",
    )
    origins = joined("/".join(frame.key[i]) for i in upper.outside)
    out["exterior"].append(
        dict(
            tag,
            active=len(state.requirements),
            root_sets=model.ways,
            external_in=len(minimum - g.interior),
            must_add=len(upper.outside),
            outside_in=origins,
            valid_low=1,
            valid_high=1,
            common=1,
        )
    )
    return upper.outside


def compare(g, active, cases, distribution, panels, out):
    parts = [cases[p] for p in panels]
    shared = set.intersection(*(set(d) for d in parts))
    layer = g.frame.layer
    tag = dict(layer=layer, policy=STRATEGY[layer], panels=",".join(panels))
    union = frozenset.union(*(active[p].requirements for p in panels))
    solution = g.frame.closure.solve(union)
    model = Conditional(g, solution)
    ensure(model.ways == len(shared), "joint root coverage")
    proof = exterior(model, tag, out)
    projected = {}
    total = 0
    for key in sorted(shared):
        group = [c[key] for c in parts]
        extra = group[0].extra
        ensure(all(v.extra == extra for v in group), "same root, different member blocks")
        all_locations = overlap([v.locations for v in group])
        common_model = model.specialize(extra)
        ensure(
            common_model.locations == all_locations and common_model.outside <= proof,
            "a shared local layout has no common external assignment",
        )
        n = amount(all_locations)
        later = amount(common_model.projected) if n else 0
        prior = amount(overlap([v.projected for v in group]))
        total += n
        if n:
            label = tuple(sorted(common_model.projected.items()))
            projected[label] = common_model.projected
        out["intersection"].append(
            dict(
                tag,
                id=key,
                placements=n,
                projected=later,
                prior=prior,
                missing=prior - later,
                common_external=1,
            )
        )
    fixed = sum(support(list(projected.values())).values()) if projected else 0
    any_root = sum(n for choose, n in distribution.items() if set(panels) <= set(choose))
    left, right = (len(set(c) - shared) for c in parts) if len(parts) == 2 else ("", "")
    out["comparison"].append(
        dict(
            tag,
            shared_roots=len(shared),
            first_only=left,
            second_only=right,
            placements=total,
            common_root_projected=fixed,
            any_root_projected=any_root,
            missing=any_root - fixed,
        )
    )


def compute():
    old, limits, fixed = expected()
    out = defaultdict(list)
    design = Design()
    for layer, policy in STRATEGY.items():
        frame, active, conditions = selected(design, layer, old, limits)
        g = Frame(frame)
        check_backbone(g)
        count = baseline(g, out)
        original = frame.closure.solve(())
        # Do not assume independent raw blocks: only test the upper-root
        # implications here. Counts for the original core use the stage rules.
        top = frozenset.union(*(frame.closure.implied[i] for i in g.root_ids))
        witness(frame, original, top)
        witness(frame, original, top - g.root_ids)
        out["exterior"].append(
            dict(
                layer=layer,
                policy="baseline",
                panels="baseline",
                active=0,
                root_sets=g.root.ways,
                external_in=len(top - g.interior),
                must_add=len(top - g.interior),
                outside_in=joined("/".join(frame.key[i]) for i in top - g.interior),
                valid_low=1,
                valid_high=1,
                common=1,
            )
        )
        cases, distribution = roots(g, active, conditions, fixed, out)
        for p in PANELS:
            proof = exterior(
                Conditional(g, active[p]), dict(layer=layer, policy=policy, panels=p), out
            )
            ensure(all(v.outside <= proof for v in cases[p].values()), "missing exterior literal")
            item = conditions[p]
            view = cases[p][item["low"]]
            out["retention"].append(
                dict(
                    layer=layer,
                    policy=policy,
                    panel=p,
                    original=count,
                    fixed_core=view.total,
                    fraction=str(Fraction(view.total, count)),
                    distinct_exteriors=len({v.outside for v in cases[p].values()}),
                )
            )
        for panels in (*combinations(PANELS, 2), PANELS):
            compare(g, active, cases, distribution, panels, out)
        del frame, active, g, cases
    info = dict(
        version=VERSION,
        root=FOCUS,
        rows={k: len(v) for k, v in out.items()},
        baseline=out["baseline"],
        treatments=out["conditions"],
        joint=[r for r in out["comparison"] if r["panels"] == ",".join(PANELS)],
    )
    return dict(out) | {"summary.json": dump(info)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, help="create new destination (default verifies current release)"
    )
    args = parser.parse_args()
    print(deliver(args.out or CATALOG, compute(), verify=args.out is None))


if __name__ == "__main__":
    main()
