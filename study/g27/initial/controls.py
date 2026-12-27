"""Cross-panel checks on all comparable cells. Different projected sisters are excluded."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from audit import frames, writer
from replay import PAIR, VERSIONS, Context, N, binary, check


def run(scratch, folder):
    ctx = Context()
    names = [
        "registration",
        "condition",
        "from_policy",
        "from_panel",
        "to_policy",
        "to_panel",
        "from_edges",
        "to_edges",
        "compared_edges",
        "different_sister",
        "cells",
        "equal_cells",
    ]
    with writer(folder / "controls.tsv", names) as emit:
        for v in VERSIONS:
            for a, b, rule in [
                ("z24raw", "z24cut", "collapse"),
                ("z24retained", "z24", "collapse"),
                ("z24raw", "z24retained", "subset"),
                ("z24cut", "z24", "subset"),
                ("z24", "paired_nuclear", "shared"),
                *((col, col, "runs") for col in PAIR),
            ]:
                print(v, a, b, rule, flush=True)
                first = "same_unit"
                second = "literal_runs" if rule == "runs" else first
                p = ctx.edges(first, v)
                q = ctx.edges(second, v)
                check(q.keys() <= p.keys(), "non-nested projections")
                index = {k: i for i, k in enumerate(ctx.queries(first, v))}
                right = {k: i for i, k in enumerate(ctx.queries(second, v))}
                excluded = 0
                equal = 0
                with (
                    (scratch / binary(first, v, a)).open("rb") as big,
                    (scratch / binary(second, v, b)).open("rb") as small,
                ):
                    for k, lower in q.items():
                        upper = p[k]
                        if upper.up != lower.up:
                            check(
                                rule == "runs", "unexpected change of projected parent"
                            )
                            excluded += 1
                            continue
                        if rule == "runs":
                            check(
                                tuple(
                                    tuple(i for i in g if i in ctx.maps[second, v])
                                    for g in upper[:3]
                                )
                                == lower[:3],
                                ("different arms", v, k),
                            )
                        for x, y in zip(
                            frames(big, index[k]), frames(small, right[k]), strict=True
                        ):
                            if x == y:
                                equal += 1
                                continue
                            if rule == "collapse":
                                ok = (
                                    x[:4] == y[:4]
                                    and x[4] >= y[4]
                                    and x[5] >= y[5]
                                    and x[6] >= y[6]
                                    and x[7] <= y[7]
                                )
                            else:
                                ok = (
                                    x[0] >= y[0]
                                    and x[1] >= y[1]
                                    and x[2] >= y[2]
                                    and x[3] >= y[3]
                                    and x[4] >= y[4]
                                    and x[5] >= y[5]
                                    and x[6] >= y[6]
                                    and x[7] >= y[7]
                                )
                            if not ok:
                                raise ValueError(
                                    ("non-nested cells", v, rule, a, b, k, x, y)
                                )
                n = len(q) - excluded
                emit(
                    [
                        v,
                        rule,
                        first,
                        a,
                        second,
                        b,
                        len(p),
                        len(q),
                        n,
                        excluded,
                        n * N,
                        equal,
                    ]
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    run(args.scratch, args.folder)
