"""G103. Explain pooled-plan counts through common position domains and stage guards."""

from itertools import product
from math import prod

from .pooled_membership import BASE, components, count, problem, profiles, scope, source
from .pooled_membership import HOME as G100
from .systematics import ensure, rows, tsv

HOME = BASE.parents[1] / "g103"
VERSION = "g20261229.103"


def path(f, node):
    while node:
        yield node
        node = f.parent[node]


def assemble():
    f, *_ = problem()
    terms = {r["term"] for r in rows(source(BASE, "sources.tsv.gz"))}
    plans = {r["plan"]: r for r in rows(source(G100 / "results", "plans.tsv"))}
    demand = {
        r["plan"]: set(r["dropped"].split(","))
        for r in rows(source(BASE, "options.tsv.gz"))
        if r["kind"] == "demand"
    }
    shared_drop = set.union(*demand.values())
    varying = {tuple(t.split("/")) for t in shared_drop}
    common = f.closure.solve(
        {(f.id[n, b], a) for n, b, a in [t.split("/") for t in terms - shared_drop]}
    )
    ensure(common.feasible, "common requirements")
    free, stages = scope(f, common)
    ids = {}
    for r in rows(source(G100 / "results", "effects.tsv")):
        if r["family"] == "pooled" and r["choice"] == "I":
            ids.setdefault(r["block"], []).append(int(r["index"]))
    ensure(set(ids) == {b for _, b, _ in varying}, "unmapped conflict")
    blocks = set(ids)
    units = []

    def describe(b, role):
        for u in sorted(f.d.blocks[b]):
            units.append(
                {
                    "block": b,
                    "role": role,
                    "unit": u,
                    "records": ",".join(f.d.records[u]),
                }
            )

    labels = {}
    position = []
    for b, indices in ids.items():
        describe(b, "choice")
        options = labels[b] = {}
        terms_b = {t for t in shared_drop if t.split("/")[1] == b}
        for i, r in plans.items():
            code = "".join(r["choices"][j] for j in indices)
            active = terms_b - demand[i]
            ensure(
                options.setdefault(code, active) == active, "additional dependencies"
            )
        ensure(
            len({frozenset(v) for v in options.values()}) == len(options),
            "duplicate choice",
        )
        roots = {f.parent[n] for n in free[b]} - free[b]
        (_root,) = roots
        ensure(all(n in free[b] for n, k, _ in varying if k == b), "fixed term")
        for owner in sorted(free[b] | roots):
            selected = set(path(f, owner))
            matches = [
                c
                for c, req in options.items()
                if all(
                    (n in selected) == (v == "in")
                    for n, _, v in [t.split("/") for t in req]
                )
            ]
            ensure(len(matches) <= 1, "overlapping local solutions")
            needs = []
            for n in sorted(stages):
                for j, part in enumerate(stages[n]):
                    if b in part:
                        ensure(j == len(stages[n]) - 1, "early veto")
                        if n in selected:
                            needs.append(n)
            position.append(
                {
                    "block": b,
                    "owner": owner,
                    "choice": "".join(matches),
                    "requires": ",".join(needs),
                }
            )
    ensure(
        set(product(*labels.values()))
        == {
            tuple("".join(r["choices"][j] for j in js) for js in ids.values())
            for r in plans.values()
        }
        and prod(map(len, labels.values())) == len(plans),
        "not a product",
    )
    (special,) = {r["block"] for r in position if r["choice"] and r["requires"]}
    gates = sorted({n for r in position for n in r["requires"].split(",") if n})
    guards = []
    for n in gates:
        front, later = stages[n]
        (first,) = front
        describe(first, "early")
        guards.append(
            {
                "node": n,
                "early": first,
                "late": len(later),
                "conflict_blocks": ",".join(sorted(later & blocks)),
            }
        )
    # Remove the six choice blocks. Their late-stage votes will be put back
    # one position at a time, filtering out any incompatible prefix veto.
    totals = {"": 1, **dict.fromkeys(gates, 1)}
    for bs, ns in components(free, stages):
        if not ns:
            if bs[0] not in blocks:
                for k in totals:
                    totals[k] *= len(free[bs[0]]) + 1
            continue
        tab, _ = profiles(f, free, stages, bs, ns)
        rest = {b: v for b, v in tab.items() if b not in blocks}
        value = count(rest)[0]
        for k in totals:
            if k in ns:
                bit = 1 << sum(len(stages[n]) - 1 for n in ns[: ns.index(k)])
                totals[k] *= count(
                    {
                        b: {p: w for p, w in opts.items() if not p[1] & bit}
                        for b, opts in rest.items()
                    }
                )[0]
            else:
                totals[k] *= value
    summary = []
    for b, choices in labels.items():
        for c, requests in sorted(choices.items()):
            own = [r for r in position if r["block"] == b and r["choice"] == c]
            factor = (
                sum(totals[r["requires"]] for r in own) if b == special else len(own)
            )
            summary.append(
                {
                    "block": b,
                    "indices": ",".join(map(str, ids[b])),
                    "choice": c,
                    "positions": len(own),
                    "guarded": sum(bool(r["requires"]) for r in own),
                    "includes_rest": int(b == special),
                    "factor": factor,
                    "retained": ",".join(sorted(requests)),
                }
            )
    for r in plans.values():
        active = [
            s
            for s in summary
            if s["choice"] == "".join(r["choices"][j] for j in ids[s["block"]])
        ]
        ensure(
            prod(s["factor"] for s in active) == int(r["assignments"]), "G100 mismatch"
        )
    return {
        "positions": position,
        "factors.tsv": tsv(summary),
        "guards.tsv": tsv(guards),
        "units.tsv": tsv(units),
        "other.tsv": tsv(
            [{"requires": k, "assignments": v} for k, v in totals.items()]
        ),
    }


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    from .benchmark import deliver

    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
