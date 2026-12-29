"""G97. Count full working-layer assignments, not trees or histories."""

from collections import Counter, defaultdict

from .joint_membership import BASE, problem, rows, source
from .joint_membership import HOME as SUB
from .systematics import ensure

HOME = BASE.parents[1] / "g97"
VERSION = "g20261229.97"


def conditions():
    f, current, targets, blocks, _ = problem()
    yield f, current, "record", targets, blocks
    prior = set()
    allterms = {}
    for r in rows(source(BASE, "sources.tsv.gz")):
        n, b, a = r["term"].split("/")
        t = f.id[n, b], a
        allterms[r["term"]] = t
        if r["prior"] == "1":
            prior.add(t)
    (choice,) = [
        r
        for r in rows(source(BASE, "options.tsv.gz"))
        if r["kind"] == "demand" and r["least"] == "1"
    ]
    for name, active in (
        (
            "demand",
            {allterms[x] for x in allterms.keys() - set(choice["dropped"].split(","))},
        ),
        ("prior", prior),
    ):
        state = f.closure.solve(active)
        ensure(state.feasible, "comparison infeasible")
        yield f, state, name, targets, blocks


def scope(f, state):
    optional = defaultdict(set)
    stages = {}
    for n, t in f.nodes.items():
        parts = []
        for band in t.bands:
            now = set()
            for b in band:
                i = f.id[n, b]
                if i in state.yes or i in state.no:
                    continue
                optional[b].add(n)
                now.add(b)
            if now:
                parts.append(now)
        if len(parts) > 1:
            stages[n] = parts
    return optional, stages


def components(optional, stages):
    touching = defaultdict(set)
    for n, parts in stages.items():
        for b in set.union(*parts):
            touching[b].add(n)
    todo = set(optional)
    while todo:
        bs = set()
        ns = set()
        pending = {min(todo)}
        while pending:
            b = pending.pop()
            if b in bs:
                continue
            bs.add(b)
            for n in touching[b] - ns:
                ns.add(n)
                pending.update(set.union(*stages[n]) - bs)
        todo -= bs
        yield sorted(bs), sorted(ns)


def profiles(f, optional, stages, blocks, targets, track=()):
    yes = defaultdict(int)
    no = defaultdict(int)
    width = 0
    for n in targets:
        groups = stages[n]
        for j in range(1, len(groups)):
            for b in set.union(*groups[:j]):
                no[n, b] |= 1 << width
            for b in set.union(*groups[j:]):
                yes[n, b] |= 1 << width
            width += 1
    tables = {}
    for b in blocks:
        options = Counter()
        mask = 0
        for n in optional[b]:
            mask |= no.get((n, b), 0)
        for n in optional[b] | {None}:
            selected = set()
            v = n
            while v:
                if v in optional[b]:
                    selected.add(v)
                v = f.parent[v]
            if n:
                ensure(
                    {
                        f.key[j][0]
                        for j in f.closure.implied[f.id[n, b]]
                        if f.key[j][1] == b and f.key[j][0] in optional[b]
                    }
                    == selected,
                    "non-chain",
                )
            y = z = 0
            for x in selected:
                y |= yes.get((x, b), 0)
                z |= no.get((x, b), 0)
            # One block occurs at most once per cut. Missing early votes veto later votes.
            pattern = "".join(str(int(x in selected)) for x in track)
            options[y, mask ^ z, pattern] += 1
        tables[b] = options
    return tables, width


def count(tables):
    """Take out broad blocks that can use at most one gate, then combine local veto counts."""
    from functools import reduce
    from math import prod
    from operator import or_

    masks = {
        b: reduce(or_, (u | v for u, v, _ in table)) for b, table in tables.items()
    }
    broad = {b for b, mask in masks.items() if mask.bit_count() > 4}
    sizes = Counter()
    for b in broad:
        ensure(
            all(
                not z and (not y or (y.bit_count() == 1 and m == 1))
                for (y, z, _), m in tables[b].items()
            ),
            "not a unit broad signature",
        )
        sizes[masks[b]] += 1
    small = set(tables) - broad
    live = reduce(or_, sizes, 0)
    groups = []
    while small:
        pick = min(small)
        small.remove(pick)
        chosen = {pick}
        scope = masks[pick]
        while more := {q for q in small if masks[q] & scope}:
            chosen.update(more)
            small -= more
            scope |= reduce(or_, (masks[q] for q in more))
        groups.append((scope, chosen))
    ensure(not live & ~reduce(or_, (m for m, _ in groups), 0), "uncovered gate")
    axes = sorted(sizes)
    dp = {(0,) * len(axes): 1}
    peak = 1
    width = 0
    for scope, members in groups:
        width = max(width, scope.bit_count())
        ensure(scope.bit_count() <= 10, "gate width too large")
        choices = {(0, 0): 1}
        for b in sorted(members):
            nxt = defaultdict(int)
            for (y, z), w in choices.items():
                for (t, u, _), v in tables[b].items():
                    if not (t & z or u & y):
                        nxt[y | t, z | u] += w * v
            choices = nxt
            peak = max(peak, len(choices))
        local = Counter()
        for (_, z), weight in choices.items():
            local[tuple((z & axis).bit_count() for axis in axes)] += weight
        mix = Counter()
        for x, k in dp.items():
            for y, h in local.items():
                mix[tuple(a + b for a, b in zip(x, y, strict=True))] += k * h
        dp = mix
        peak = max(peak, len(dp))
    weights = {}
    for b in sorted(broad):
        neutral = tables[b][0, 0, ""]
        ensure(neutral > 0, "missing empty choice")
        weights[b] = [
            neutral + masks[b].bit_count() - k for k in range(masks[b].bit_count() + 1)
        ]
    total = 0
    report = []
    for keys, m in sorted(dp.items()):
        loss = dict(zip(axes, keys, strict=True))
        contribution = m * prod(weights[b][loss[masks[b]]] for b in broad)
        total += contribution
        report.append((keys, m, contribution))
    return total, len(broad), width, peak, report, axes


def assemble():
    from math import prod

    from .systematics import tsv

    totals = []
    info = []
    narrow = []
    dominant = []
    for f, s, mode, targets, blocks in conditions():
        optional, stages = scope(f, s)
        product_all = 1
        maximum = 1
        grouped = list(components(optional, stages))
        print(mode, len(optional), len(stages), len(grouped), flush=True)
        for index, (bs, ns) in enumerate(grouped):
            tables, width = profiles(f, optional, stages, bs, ns)
            observed = {}
            special = None
            if mode == "record" and set(bs) & set(blocks):
                ensure(set(bs) >= set(blocks), "projection split unexpectedly")
                special, _ = profiles(f, optional, stages, bs, ns, targets)
                for b in blocks:
                    (prior,) = [
                        r["bits"]
                        for r in rows(source(SUB / "results", "patterns.tsv"))
                        if r["block"] == b and r["prior"] == "1"
                    ]
                    counter = Counter()
                    for (_, _, code), m in special[b].items():
                        counter[code] += m
                    observed[b] = (counter, prior)
                    ensure(
                        all(z == 0 for _, z, _ in special[b]), "unexpected prerequisite"
                    )
                    ensure(
                        special[b][0, 0, prior]
                        > max(v for p, v in counter.items() if p != prior),
                        "no strict dominance",
                    )
                    dominant.append(
                        {
                            "block": b,
                            "prior": prior,
                            "positions": counter[prior],
                            "neutral": special[b][0, 0, prior],
                            "strongest_other": max(
                                v for p, v in counter.items() if p != prior
                            ),
                        }
                    )
            total, removed, peak_width, peak, weights, axes = count(tables)
            projected = None
            if special:
                restricted = dict(tables)
                for b, (_, prior) in observed.items():
                    restricted[b] = Counter(
                        {
                            (u, v, ""): m
                            for (u, v, k), m in special[b].items()
                            if k == prior
                        }
                    )
                projected = count(restricted)[0]
            if ns:
                for key, mass, add in weights:
                    narrow.append(
                        {
                            "mode": mode,
                            "component": index,
                            "losses": ",".join(map(str, key)),
                            "narrow_weight": mass,
                            "contribution": add,
                        }
                    )
            info.append(
                {
                    "mode": mode,
                    "component": index,
                    "blocks": ",".join(bs),
                    "targets": ",".join(ns),
                    "axes": ",".join(map(str, axes)),
                    "cuts": width,
                    "wide": removed,
                    "largest": peak_width,
                    "peak": peak,
                    "total": total,
                    "prior_projection": projected or "",
                }
            )
            product_all *= total
            maximum *= projected or total
        totals.append(
            {
                "mode": mode,
                "variables": len(f.key),
                "free": sum(map(len, optional.values())),
                "blocks": len(optional),
                "coupled": len(stages),
                "components": len(grouped),
                "independent": prod(len(v) + 1 for v in optional.values()),
                "assignments": product_all,
                "prior_projection": maximum if mode == "record" else "",
            }
        )
    return {
        "summary.tsv": tsv(totals),
        "components": info,
        "weights": narrow,
        "dominance.tsv": tsv(dominant),
    }


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    from .benchmark import deliver

    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
