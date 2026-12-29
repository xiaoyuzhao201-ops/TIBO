"""G88. Reconstruct the pooled split graph and each direct material witness."""

from collections import defaultdict

from .boundary_input import STUDY, Design
from .boundary_logic import Framework, requirements
from .choice_intersections_input import describe
from .conflict_choices_sources import panels, triggers
from .early_decisions import source
from .sensitivity_results import PANELS, block_source
from .systematics import ensure, rows

HOME = STUDY / "g88"
VERSION = "g20261229.88"


def inputs():
    d = Design()
    frame = Framework(d, "working")
    supports = defaultdict(set)
    providers = defaultdict(set)
    for g in ("g40", "g41"):
        for r in rows(source(STUDY / g / "scores", "profiles.tsv.gz")):
            if not triggers(r, "split"):
                continue
            m = r["record"]
            u = d.unit[m]
            ensure(u == r["unit"], "record identity")
            k = r["node"], d.block[u]
            if k not in frame.id:
                continue
            term = frame.id[k], "in" if r["question"] == "I" else "out"
            supports[term].add(m)
            providers[r["panel"]].add(term)
    baseline = set()
    for p in PANELS:
        expected = frame.demands(requirements(block_source(p))["working"])["split"]
        remove = {u for pair in frame.closure.clash(expected) for u in pair}
        baseline.update(expected - remove)
        ensure(
            set.union(*(providers[v] for v in panels(p))) == expected,
            "panel replay " + p,
        )
    graph = frame.closure.clash(supports)
    known = {
        frozenset((r["first"], r["second"]))
        for r in rows(source(STUDY / "g56/results", "edges.tsv"))
        if r["layer"] == "working"
    }
    ensure(
        {frozenset(describe(frame, t) for t in pair) for pair in graph} == known,
        "G56 graph",
    )
    return frame, supports, graph, baseline


def minimal(clauses):
    """Multiply a monotone conjunction of disjunctions and discard strict supersets."""
    family = {frozenset()}
    for a, b in clauses:
        options = {old | group for old in family for group in (a, b)}
        family = set()
        for choice in sorted(options, key=len):
            if not any(done <= choice for done in family):
                family.add(choice)
    return sorted(family, key=lambda x: (len(x), sorted(x)))


def families(frame, supports, graph):
    for kind, costs in (
        ("demand", {t: frozenset([describe(frame, t)]) for t in supports}),
        ("record", {t: frozenset(m) for t, m in supports.items()}),
        (
            "unit",
            {
                t: frozenset(frame.d.unit[m] for m in witnesses)
                for t, witnesses in supports.items()
            },
        ),
    ):
        sets = minimal((costs[a], costs[b]) for a, b in graph)
        yield kind, costs, sets
