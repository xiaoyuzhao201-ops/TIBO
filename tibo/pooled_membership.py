"""G100. Count full membership assignments for every pooled maximal solution."""

import argparse
from collections import defaultdict
from itertools import combinations
from math import prod
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .full_membership import HOME as LAST
from .full_membership import components, count, profiles, scope
from .joint_membership import BASE, problem
from .systematics import ensure, rows, tsv

HOME = BASE.parents[1] / "g100"
VERSION = "g20261229.100"


def assemble():
    f, *_ = problem()
    terms = {}
    for r in rows(source(BASE, "sources.tsv.gz")):
        n, b, v = r["term"].split("/")
        terms[r["term"]] = (f.id[n, b], v)
    labels = {v: k for k, v in terms.items()}
    edges = sorted((labels[a], labels[b]) for a, b in f.closure.clash(terms.values()))
    dual = sorted(
        {
            a.rsplit("/", 1)[0]
            for a, b in edges
            if a.rsplit("/", 1)[0] == b.rsplit("/", 1)[0]
        }
    )
    ensure(len(dual) == 7, "direct pairs")
    options = [r for r in rows(source(BASE, "options.tsv.gz")) if r["kind"] == "demand"]
    kept = {r["plan"]: set(r["dropped"].split(",")) for r in options}
    disjoint = []
    for i, j in combinations(kept, 2):
        both = kept[i] & kept[j]
        a, b = next((a, b) for a, b in edges if a not in both and b not in both)
        disjoint.append({"plan": i, "other": j, "first": a, "second": b})
    plans = []
    components_seen = {}
    pieces = []
    for r in options:
        i = r["plan"]
        if int(i) % 10 == 0:
            print("plan", i, flush=True)
        removed = kept[i]
        checkset = set()
        for a, b in edges:
            ensure(a in removed or b in removed, "clash")
            if (a in removed) != (b in removed):
                checkset.add(a if a in removed else b)
        ensure(checkset == removed, "not minimal")
        requests = {t for label, t in terms.items() if label not in removed}
        state = f.closure.solve(requests)
        ensure(state.feasible, "incompatible")
        optional, stages = scope(f, state)
        ensure(sum(map(len, optional.values())) == int(r["open"]), "old freedom")
        factors = []
        for bs, ns in components(optional, stages):
            if not ns:
                total = len(optional[bs[0]]) + 1
            else:
                signature = (
                    tuple(ns),
                    tuple((b, tuple(sorted(optional[b]))) for b in bs),
                )
                if signature not in components_seen:
                    tables, _ = profiles(f, optional, stages, bs, ns)
                    components_seen[signature] = count(tables)[0]
                total = components_seen[signature]
            factors.append(total)
            if ns:
                pieces.append(
                    {
                        "plan": i,
                        "first": bs[0],
                        "blocks": len(bs),
                        "targets": len(ns),
                        "assignments": total,
                    }
                )
        assignment = prod(factors)
        status = ""
        for item in dual:
            pos, neg = (item + "/" + s in removed for s in ("in", "out"))
            ensure(pos != neg, "unresolved direct pair")
            status += "O" if pos else "I"
        plans.append(
            {
                "plan": i,
                "cost": r["cost"],
                "six": r["six"],
                "choices": status,
                "open": r["open"],
                "components": len(factors),
                "assignments": assignment,
            }
        )
    values = sorted([a["assignments"] for a in plans], reverse=True)
    (expected,) = [
        r
        for r in rows(source(LAST / "results", "summary.tsv"))
        if r["mode"] == "demand"
    ]
    ensure(plans[0]["assignments"] == int(expected["assignments"]), "G97 mismatch")
    for a in plans:
        a["rank"] = 1 + values.index(a["assignments"])
    summary = []
    effects = []
    pairs = []
    for name, samples in (
        ("pooled", plans),
        ("each", [a for a in plans if a["six"]]),
        ("other", [a for a in plans if not a["six"]]),
    ):
        summary.append(
            {
                "family": name,
                "plans": len(samples),
                "distinct": len({r["assignments"] for r in samples}),
                "assignments": sum(a["assignments"] for a in samples),
                "minimum": min(a["assignments"] for a in samples),
                "maximum": max(a["assignments"] for a in samples),
            }
        )
        for j, code in enumerate(dual):
            node, block = code.split("/")
            for action in ("I", "O"):
                event = [a for a in samples if a["choices"][j] == action]
                effects.append(
                    {
                        "family": name,
                        "index": j,
                        "node": node,
                        "block": block,
                        "choice": action,
                        "count": len(event),
                        "plans": ",".join(a["plan"] for a in event),
                        "assignments": sum(a["assignments"] for a in event),
                    }
                )
            if name != "pooled":
                continue
            groups = defaultdict(list)
            for a in samples:
                v = a["choices"]
                groups[v[:j] + v[j + 1 :]].append(a)
            for other, group in sorted(groups.items()):
                for x in group:
                    if x["choices"][j] != "I":
                        continue
                    for y in group:
                        if y["choices"][j] == "O":
                            pairs.append(
                                {
                                    "index": j,
                                    "node": node,
                                    "block": block,
                                    "other": other,
                                    "plan_in": x["plan"],
                                    "plan_out": y["plan"],
                                    "count_in": x["assignments"],
                                    "count_out": y["assignments"],
                                    "cost_in": x["cost"],
                                    "cost_out": y["cost"],
                                }
                            )
    return {
        "summary.tsv": tsv(summary),
        "plans.tsv": tsv(plans),
        "effects.tsv": tsv(effects),
        "comparisons": pairs,
        "components": pieces,
        "separation": disjoint,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
