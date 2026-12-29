"""Restrict the positive cost ratio only when the omitted domain is proved empty."""

from contextlib import contextmanager

from study.g42.independent.scores import COSTS, ROOTS
from study.g62.independent import canonical, pareto
from study.g62.independent.pareto import check, spectra


def bound(case, treatment):
    if case != ("g40", "strict", "tbu58aeca9b70144b22845b"):
        return 0
    return 1 if treatment in ("screened", "direct_screened", "submerged") else 2


def clear():
    for fn in (
        pareto.attach,
        pareto.refinements,
        canonical.bad,
        canonical.keep,
        canonical.broken_path,
        canonical.unlinked,
    ):
        fn.cache_clear()


@contextmanager
def restrict(a, b, fixed=False):
    check(pareto.WINDOW is None and a > 0 and b > 0, "invalid price restriction")
    clear()
    pareto.WINDOW = (a, b, fixed)
    try:
        yield
    finally:
        pareto.WINDOW = None
        clear()


def clipped(compute, structure, obs, floor):
    """Point checks independent of the interval calculation, including ALL ties."""
    check((floor, 1) in COSTS, "unverified floor")
    amounts = {}
    for a, b in COSTS:
        cost = f"{a}:{b}"
        with restrict(a, b, True):
            points = spectra(compute(structure, obs))
            for root in ROOTS:
                amounts[root, cost] = points[root, cost]
                if (a, b) == (floor, 1):
                    gains = [
                        int(term.split(",")[1])
                        for _, text in points[root, cost]
                        for term in text.split("|")
                    ]
                    # Min slope of every optimum at the boundary must exceed
                    # one. Below it, optimal slopes can only be larger.
                    check(gains and min(gains) > 1, "cannot omit lower domain")
    with restrict(floor, 1):
        table = compute(structure, obs)
        overlap = spectra(table)
        for a, b in COSTS:
            if a >= b * floor:
                for root in ROOTS:
                    key = (root, f"{a}:{b}")
                    check(amounts[key] == overlap[key], "inconsistent window overlap")
    return table, amounts
