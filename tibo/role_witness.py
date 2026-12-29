"""G69. Reconstruct and explain every minimum two-source loss at the individual record level."""

import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, Design
from .boundary_logic import Framework
from .boundary_scores import flags, read_profiles
from .joint_withdrawal import SOURCES, inputs
from .placement_dp import bits
from .reference_scores import category
from .role_withdrawal import HOME
from .systematics import ensure


def pairs():
    """Expand the axis classes only for targets whose smallest failure needs two sources."""
    classes = defaultdict(list)
    for r in inputs(69, "roles.tsv.gz"):
        classes[r["layer"], int(r["bit"]), int(r["index"])].append(r["anchor"])
    lost = {
        (r["layer"], r["node"], int(r["onekp"]), int(r["chen"])): int(
            r["loss_mask"], 16
        )
        | int(r["change_mask"], 16)
        for r in inputs(69, "exceptions.tsv.gz")
    }
    targets = {
        (r["layer"], r["node"]): r["original"]
        for r in inputs(69, "groups.tsv")
        if r["min_axes"] == "2"
    }
    for r in inputs(69, "members.tsv.gz"):
        layer, node = r["layer"], r["node"]
        m = int(r["mask"])
        if (layer, node) not in targets or m.bit_count() != 2 or not r["status"]:
            continue
        cells = 0
        for o, c in sorted({(o, c) for l, n, o, c in lost if l == layer and n == node}):
            if (o and not m & 2) or (c and not m & 4):
                continue
            for z in bits(lost[layer, node, o, c]):
                for a, b, d in product(
                    *(classes[layer, bit, v] for bit, v in ((1, z), (2, o), (4, c)))
                ):
                    if (bool(a) + 2 * bool(b) + 4 * bool(d)) == m:
                        yield (
                            layer,
                            node,
                            m,
                            dict(zip(SOURCES, (a, b, d), strict=True)),
                            targets[layer, node],
                        )
                        cells += 1
        ensure(cells == int(r["lost"]) + int(r["changed"]), "incomplete pair list")


def forcing(frame, original, i):
    active = original.requirements
    if i in original.yes:
        terms = {k for k in active if k[1] == "in" and i in frame.closure.implied[k[0]]}
    else:
        ensure(i in original.no, "not initially forced")
        key = (i, "in")
        edges = frame.closure.clash(active | {key})
        terms = {v for pair in edges for v in pair if v != key}
    ensure(terms, "no explanation for forced variable")
    return terms


def compute():
    cases = list(pairs())
    wanted = {(p, a) for _, _, _, choice, _ in cases for p, a in choice.items() if a}
    d = Design()
    original = defaultdict(set)
    raw = {}
    for n, p, q, u, record, _, num, v, ne, e, no, o in read_profiles():
        if flags(q, v, e, o) & 3:
            key = (p, n, u, q)
            original[n, d.block[u], q].add(key)
            raw[key] = (record, num, v, ne, e, no, o)
    after = defaultdict(dict)
    for r in inputs(54, "changes.tsv.gz", "scores"):
        a, p = r["anchor"], r["panel"]
        if (p, a) in wanted:
            key = tuple(r[k] for k in ("panel", "node", "unit", "question"))
            after[p, a][key] = r
    tables = defaultdict(list)
    for layer in LAYERS:
        f = Framework(d, layer)
        initial = {
            (f.id[n, b], "in" if q == "I" else "out"): ks
            for (n, b, q), ks in original.items()
            if (n, b) in f.id
        }
        base = f.closure.solve(initial, True)
        for l, target, m, choice, identity in cases:
            if l != layer:
                continue
            tag = dict(
                layer=l,
                node=target,
                mask=m,
                **{p.split("-")[0]: d.anchor.get(a, "") for p, a in choice.items()},
            )
            for step in (0, *(1 << i for i in bits(m)), m):
                changed = {}
                for p, a in choice.items():
                    if a and step & SOURCES[p]:
                        changed.update(after[p, a])
                terms = {k for k, keys in initial.items() if keys - changed.keys()}
                for (p, n, u, q), r in changed.items():
                    b = d.block[u]
                    if (n, b) in f.id and flags(
                        q, r["vote"], r["half0"], r["half1"]
                    ) & 3:
                        terms.add((f.id[n, b], "in" if q == "I" else "out"))
                plain = f.closure.solve(terms)
                result = plain if plain.feasible else f.closure.solve(terms, True)
                low, high, ways = f.bounds(target, result)
                core = d.core(target)
                tables["states"].append(
                    dict(
                        **tag,
                        step=step,
                        requests=len(terms),
                        conflicts=len(plain.conflicts),
                        deferred=len(result.deferred),
                        ways=ways,
                        min_units=len(low | core),
                        max_units=len(high | core),
                        low=d.group(low | core),
                        high=d.group(high | core),
                    )
                )
                if step != m:
                    ensure(
                        ways == 1 and identity == d.group(low | core),
                        "nonminimal example",
                    )
                    continue
                ensure(ways > 1, "unexpected new unique result")
                for i in f.indices[target]:
                    if i in result.yes or i in result.no:
                        continue
                    _, block = f.key[i]
                    for k in sorted(forcing(f, base, i)):
                        n, b, action = f.literals(k)
                        effect = dict(
                            **tag,
                            block=block,
                            was="in" if i in base.yes else "out",
                            units=",".join(sorted(d.blocks[block])),
                            cause=n,
                            cause_block=b,
                            action=action,
                        )
                        ensure(
                            k not in result.requirements,
                            "active support for open variable",
                        )
                        tables["effects"].append(
                            dict(
                                **effect,
                                reason="deferred" if k in result.deferred else "absent",
                            )
                        )
                        for key in sorted(initial[k]):
                            p, _, u, q = key
                            a = choice[p]
                            record, num, v, ne, e, no, o = raw[key]
                            r = changed.get(key)
                            tables["votes"].append(
                                dict(
                                    **effect,
                                    panel=p,
                                    unit=u,
                                    record=record,
                                    question=q,
                                    role=category(d, n, a, q) if a else "",
                                    n=num,
                                    vote=v,
                                    n0=ne,
                                    even=e,
                                    n1=no,
                                    odd=o,
                                    after_n=r["n"] if r else num,
                                    after=r["vote"] if r else v,
                                    after_n0=r["n0"] if r else ne,
                                    after0=r["half0"] if r else e,
                                    after_n1=r["n1"] if r else no,
                                    after1=r["half1"] if r else o,
                                )
                            )
    return tables


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        help="New directory. Without this option, verify the published output.",
    )
    args = parser.parse_args()
    print(deliver(args.out or HOME / "witness", compute(), args.out is None))
