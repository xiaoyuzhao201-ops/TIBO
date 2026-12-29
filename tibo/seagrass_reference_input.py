"""G58. Reconstruct strict G54 losses and distinguish a direct source from a related bound."""

from collections import defaultdict

from .boundary_input import STUDY
from .boundary_logic import Framework, requirements
from .systematics import ensure, rows

HOME = STUDY / "g58"
VERSION = "g20261227.58"
M = "tbuc596ab43cf23829a536d"
P = "tbu58aeca9b70144b22845b"
Z = "tbu826cec639b765995bbb1"
TARGETS = {M: "i10-n00092", P: "i10-n00124"}
SAMPLE = "tbuc985947af1fd7e8e7b8a"
PANEL = "z24-loci"
PHYL = (("i10-n00114", "I"), ("i10-n00124", "O"))
STUDIES = {"z24-loci": "nuclear", "onekp-loci": "onekp", "chen-loci": "chen"}
ALTERNATE = {
    "z24-retained": "z24-loci",
    "z24-contracted": "z24-loci",
    "z24-raw": "z24-loci",
    "onekp-uncontracted": "onekp-loci",
    "chen-contracted": "chen-loci",
}
PRIMARY = {**{p: p for p in STUDIES}, **ALTERNATE}
BASE = STUDY / "g40/scores"
G54 = STUDY / "g54"
LAY = "strict"


def voted(r):
    v = r["vote"]
    return v in ("B", "C") and v == r["half0"] == r["half1"]


def sources(frame, prior, i):
    """Every sufficient origin of i's original polarity, including sibling exclusions."""
    closure = frame.closure
    if i in prior.yes:
        return [(j, s) for j, s in prior.requirements if s == "in" and i in closure.implied[j]]
    ensure(i in prior.no, "unforced before removal")
    blocked = closure.clash(prior.requirements | {(i, "in")})
    ensure(blocked and all((i, "in") in pair for pair in blocked), "unknown exclusion")
    return [item for pair in blocked for item in pair if item != (i, "in")]


def endpoints(frame, node, result):
    lower, upper, count = frame.bounds(node, result)
    core = frame.d.core(node)
    return {
        "low": frame.d.group(lower | core),
        "high": frame.d.group(upper | core),
        "min_units": len(lower | core),
        "max_units": len(upper | core),
        "ways": count,
        "unique": int(count == 1),
    }


def verify_endpoints(condition, summary, node):
    match = [
        r
        for r in rows(G54 / "results/endpoints.tsv.gz")
        if (r["layer"], r["policy"], r["node"]) == (LAY, "split", node)
        and int(r["mask"], 16) & (1 << condition)
    ]
    ensure(
        len(match) == 1 and all(match[0][k] == str(v) for k, v in summary.items()),
        "unexpected G54 endpoint",
    )


def trace(d):
    frame = Framework(d, LAY)
    masks = requirements(BASE / "blocks.tsv.gz")[LAY]
    before = frame.closure.solve(frame.demands(masks)["split"])
    ensure(before.feasible, "inconsistent G40")
    conditions = {
        r["anchor"]: int(r["index"])
        for r in rows(G54 / "results/index.tsv.gz")
        if r["layer"] == LAY and r["policy"] == "split" and r["anchor"] in TARGETS
    }
    chains = []
    limits = []
    direct = set()
    for t, target in TARGETS.items():
        labels = dict(masks)
        for r in rows(G54 / "scores/blocks.tsv.gz"):
            if r["anchor"] != t or r["layer"] != LAY:
                continue
            k = r["node"], r["block"]
            ensure(sum(x << j for j, x in enumerate(labels[k])) == int(r["before"]), "G54 baseline")
            labels[k] = tuple((int(r["after"]) >> j) & 1 for j in range(4))
        after = frame.closure.solve(frame.demands(labels)["split"])
        ensure(after.feasible and not after.deferred, "unexpected hard conflict")
        lost = before.requirements - after.requirements
        ensure(not (after.requirements - before.requirements), "new signed requirement")
        # Include the companion loss at the immediate parent as an explicit check.
        affected = sorted({target} | {frame.key[i][0] for i, _ in lost})
        for n in affected:
            side = "target" if n == target else "companion"
            for phase, condition, result in (
                ("before", 0, before),
                ("after", conditions[t], after),
            ):
                edge = endpoints(frame, n, result)
                verify_endpoints(condition, edge, n)
                limits.append(
                    {
                        "anchor": t,
                        "target": target,
                        "node": n,
                        "relation": side,
                        "phase": phase,
                        **edge,
                    }
                )
            opened = [
                j
                for j in frame.indices[n]
                if j in (before.yes | before.no) - (after.yes | after.no)
            ]
            ensure(opened and limits[-2]["unique"] and not limits[-1]["unique"], "identity loss")
            for j in opened:
                origins = sources(frame, before, j)
                ensure(origins and set(origins) <= lost, "open with surviving origin")
                for i, sign in sorted(origins):
                    source, b = frame.key[i]
                    direct.add((t, source, b, sign))
                    chains.append(
                        {
                            "anchor": t,
                            "target": target,
                            "relation": side,
                            "node": n,
                            "block": frame.key[j][1],
                            "previous": "in" if j in before.yes else "out",
                            "source_node": source,
                            "source_block": b,
                            "action": sign,
                            "direct": int(i == j),
                        }
                    )
    ensure(len(direct) == 5, "unexpected origin count")
    return direct, chains, limits


def questions(d, direct):
    qmap = defaultdict(set)
    origin = {}
    for t, n, b, sign in sorted(direct):
        q = "I" if sign == "in" else "O"
        for u in d.blocks[b]:
            origin[n, q, u] = t, b
    triggered = []
    for r in rows(BASE / "profiles.tsv.gz"):
        n, q, u = r["node"], r["question"], r["unit"]
        if (n, q, u) not in origin or not voted(r):
            continue
        t, b = origin[n, q, u]
        key = (t, n, u, q)
        qmap[key].add(r["panel"])
        triggered.append({"anchor": t, "block": b, **r})
    ensure(
        len(qmap) == 12
        and len(triggered) == 13
        and {(r["anchor"], r["node"], r["block"]) for r in triggered}
        == {(t, n, b) for t, n, b, s in direct},
        "missing direct sources",
    )
    return sorted(qmap), triggered


def physical(d, n):
    left, right = d.tree.children[n]
    (sister,) = (k for k in d.tree.children[d.tree.parent[n]] if k != n)
    return {
        record: side
        for side, node in zip("LRC", (left, right, sister), strict=True)
        for record in d.tree.descendants(node)
    }


def coverage(d, qs):
    table = []
    for t, n, u, q in qs:
        for panel, s in STUDIES.items():
            m, e = d.samples[u].get(s, ("", 0))
            a, anchor = d.samples[t].get(s, ("", 0))
            registered = {
                i: physical_role
                for record, physical_role in physical(d, n).items()
                if (i := d.registered[s].get(record))
            }
            role = registered.get(anchor, "D") if anchor else "-"
            l, r, c = map(len, d.arms(n, panel))
            table.append(
                {
                    "anchor": t,
                    "node": n,
                    "unit": u,
                    "question": q,
                    "panel": panel,
                    "record": m,
                    "tip": e,
                    "reference": a,
                    "t": anchor,
                    "role": role,
                    "L": l,
                    "R": r,
                    "C": c,
                    "D": len(d.registered[s]) - l - r - c,
                }
            )
    return table
