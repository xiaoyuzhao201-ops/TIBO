"""Post hoc G56 proof by shared vertices and extensions of individually maximal choices."""

from collections import Counter, defaultdict
from itertools import combinations

from .choice_intersections_input import describe
from .sensitivity_results import PANELS
from .systematics import ensure


def check_lifts(active, adjacency, choices):
    """Recover all local choices from just their retained common vertices.

    If all edges touch C, vertices outside C have only C as neighbors. Such a
    vertex must be kept exactly when none of those neighbors has been kept.
    When the incidence sets form a chain, a plan on the smaller set extends
    to every larger one while preserving the votes of the smaller set.
    """
    common = frozenset.intersection(*active.values())
    private = frozenset.union(*active.values()) - common
    ensure(
        all(adjacency[v] <= common for v in private),
        "an edge lies entirely outside the shared vertices",
    )
    order = sorted(active, key=lambda p: len(active[p]))
    ensure(all(active[p] <= active[q] for p, q in zip(order, order[1:])), "incomparable panels")
    patterns = {}
    for p in active:
        group = patterns[p] = {}
        for x in choices[p]:
            mark = common - x.kept
            recovered = (common - mark) | {v for v in active[p] - common if adjacency[v] <= mark}
            ensure(
                recovered == x.kept and mark not in group, "shared pattern did not determine plan"
            )
            group[mark] = x
    for p, q in combinations(order, 2):
        ensure(patterns[p].keys() <= patterns[q].keys(), "missing extension")
        for mark, x in patterns[p].items():
            y = patterns[q][mark]
            ensure(x.kept == y.kept & active[p], "a smaller panel choice was changed")
    return common, patterns


def analyze(plans, out):
    frame = plans.frame
    common, patterns = check_lifts(plans.active, plans.adjacency, plans.choices)

    def labels(terms):
        return ",".join(sorted(describe(frame, v) for v in terms))

    for p in PANELS:
        domain = plans.active[p]
        out["vertices"].append(
            dict(
                layer=frame.layer,
                panel=p,
                common=len(common),
                extra=len(domain - common),
                extras=labels(domain - common),
                n=len(patterns[p]),
            )
        )
        for mark, option in patterns[p].items():
            blocked = {v for v in domain - common if v not in option.kept}
            out["patterns"].append(
                dict(
                    layer=frame.layer,
                    panel=p,
                    plan=option.plan,
                    pattern=labels(mark),
                    discarded_extra=labels(blocked),
                    retained_extra=labels(domain - common - blocked),
                    maximum=int(option.maximum),
                    allowed=",".join(q for q in PANELS if mark in patterns[q]),
                )
            )
    for row in out["subsets"]:
        if row["layer"] != frame.layer:
            continue
        group = row["panels"].split(",")
        marks = set.intersection(*(set(patterns[p]) for p in group))
        largest = sum(all(patterns[p][m].maximum for p in group) for m in marks)
        ensure(
            len(marks)
            == min(len(patterns[p]) for p in group)
            == row["compatible"]
            == row["consistent"]
            and largest == row["maximum"],
            "lifted pattern disagrees with direct join",
        )
    for r in out["support"]:
        if r["layer"] == frame.layer:
            choice = plans.choices[r["panel"]][r["plan"]]
            mark = common - choice.kept
            admitted = all(
                mark in patterns[p] for i, p in enumerate(PANELS) if r["mask"] & (1 << i)
            )
            ensure(int(admitted) == r["compatible"], "extension multiplicity")


def delta_profiles(layer, out):
    states = defaultdict(Counter)
    n = sum(row["layer"] == layer for row in out["joint"])
    for r in out.get("delta", ()):
        if r["layer"] == layer:
            states[r["node"], r["block"]][r["action"]] += 1
    for (node, block), stat in sorted(states.items()):
        free = n - sum(stat.values())
        ensure(free >= 0, "duplicate forced value")
        out["effects"].append(
            dict(layer=layer, node=node, block=block, yes=stat["in"], no=stat["out"], open=free)
        )
