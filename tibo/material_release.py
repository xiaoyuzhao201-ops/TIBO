"""G88. Exact pooled relaxations by demand, source record or registered unit."""

import argparse
from collections import Counter
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .material_release_inputs import HOME, STUDY, describe, families, inputs
from .root_domains import witness
from .systematics import ensure, rows, tsv


def code(state, i):
    return "I" if i in state.yes else "O" if i in state.no else "?"


def totals(frame, state):
    witness(frame, state, state.yes)
    free = len(frame.key) - len(state.yes) - len(state.no)
    unique = sum(
        all(i in state.yes or i in state.no for i in frame.indices[n])
        for n in frame.nodes
    )
    return {
        "retained": len(state.requirements),
        "unique": unique,
        "forced_in": len(state.yes),
        "forced_out": len(state.no),
        "open": free,
    }


def assemble():
    frame, supports, graph, prior = inputs()
    previous = frame.closure.solve(prior)
    counts = totals(frame, previous)
    (ref,) = [
        r
        for r in rows(source(STUDY / "g56/results", "prior.tsv"))
        if r["layer"] == "working"
    ]
    ensure(all(int(ref[k]) == v for k, v in counts.items()), "G56 baseline")
    six = {
        r["dropped"]: r
        for r in rows(source(STUDY / "g56/results", "joint.tsv"))
        if r["layer"] == "working"
    }
    active = {v for pair in graph for v in pair}
    sources = []
    for t, ids in sorted(supports.items()):
        sources.append(
            {
                "term": describe(frame, t),
                "conflict": int(t in active),
                "prior": int(t in prior),
                "records": ",".join(sorted(ids)),
                "units": ",".join(sorted({frame.d.unit[m] for m in ids})),
            }
        )
    options, summary, details = [], [], []
    atoms = [
        {"node": n, "block": b, "prior": code(previous, i)}
        for i, (n, b) in enumerate(frame.key)
    ]
    for kind, costs, sets in families(frame, supports, graph):
        minimum = len(sets[0])
        short = [s for s in sets if len(s) == minimum]
        yes = Counter()
        no = Counter()
        best_yes = Counter()
        best_no = Counter()
        for number, taken in enumerate(sets):
            dropped = {t for t, v in costs.items() if v <= taken}
            state = frame.closure.solve(supports.keys() - dropped)
            ensure(state.feasible, "unresolved edge")
            stats = totals(frame, state)
            names = ",".join(sorted(describe(frame, t) for t in dropped))
            match = six.pop(names, None) if kind == "demand" else None
            if match:
                ensure(
                    all(int(match[k]) == v for k, v in stats.items()), "G56 mismatch"
                )
            options.append(
                dict(
                    kind=kind,
                    plan=number,
                    cost=len(taken),
                    least=int(len(taken) == minimum),
                    released=",".join(sorted(taken)),
                    dropped=names,
                    off_graph=len(dropped - active),
                    six=match["plans"] if match else "",
                    **stats,
                )
            )
            yes.update(state.yes)
            no.update(state.no)
            if len(taken) == minimum:
                best_yes.update(state.yes)
                best_no.update(state.no)
                for n in frame.nodes:
                    if not any(
                        code(previous, i) != code(state, i) for i in frame.indices[n]
                    ):
                        continue
                    low, high, nways = frame.bounds(n, state)
                    oldlow, oldhigh, oldways = frame.bounds(n, previous)
                    details.append(
                        {
                            "kind": kind,
                            "plan": number,
                            "node": n,
                            "prior_sets": oldways,
                            "sets": nways,
                            "new_required": ",".join(sorted(low - oldlow)),
                            "lost_required": ",".join(sorted(oldlow - low)),
                            "new_possible": ",".join(sorted(high - oldhigh)),
                            "lost_possible": ",".join(sorted(oldhigh - high)),
                        }
                    )
        for i, a in enumerate(atoms):
            a.update(
                {
                    kind + "_yes": yes[i],
                    kind + "_no": no[i],
                    kind + "_min_yes": best_yes[i],
                    kind + "_min_no": best_no[i],
                }
            )
        summary.append(
            {
                "kind": kind,
                "minimal": len(sets),
                "minimum": minimum,
                "solutions": len(short),
                "mandatory": ",".join(sorted(frozenset.intersection(*short))),
                "optional": ",".join(
                    sorted(frozenset.union(*short) - frozenset.intersection(*short))
                ),
                "always_in": sum(n == len(short) for n in best_yes.values()),
                "always_out": sum(n == len(short) for n in best_no.values()),
                "in_all_minimal": sum(n == len(sets) for n in yes.values()),
                "out_all_minimal": sum(n == len(sets) for n in no.values()),
            }
        )
    ensure(not six, "unmatched G56 plans")
    return {
        "summary.tsv": tsv(summary),
        "sources": sources,
        "options": options,
        "variables": atoms,
        "changes": details,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
