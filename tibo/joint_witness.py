"""Explain G66 interactions via source-specific support and exact member bounds."""

import argparse
from collections import defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, Design
from .boundary_logic import Framework
from .boundary_scores import flags, read_profiles
from .joint_withdrawal import HOME, SOURCES, inputs
from .reference_scores import category
from .systematics import ensure


def compute():
    d = Design()
    cases = list(inputs(66, "interactions.tsv"))
    wanted = {r["first"] for r in cases}
    original = defaultdict(set)
    detail = {}
    for n, p, q, u, record, _, num, v, ne, e, no, o in read_profiles():
        if flags(q, v, e, o) & 3:
            k = p, n, u, q
            original[n, d.block[u], q].add(k)
            detail[k] = (record, num, v, ne, e, no, o)
    delta = defaultdict(dict)
    for r in inputs(54, "changes.tsv.gz", "scores"):
        if r["anchor"] in wanted:
            key = tuple(r[z] for z in ("panel", "node", "unit", "question"))
            delta[r["anchor"]][key] = r
    effects, states, votes = [], [], []
    for l in LAYERS:
        frame = Framework(d, l)
        for c in cases:
            if c["layer"] != l:
                continue
            a, target = c["first"], c["node"]
            tag = {"layer": l, "node": target, "anchor": a, "kew": d.anchor[a]}
            before = None
            original_id = None
            for m, omit in [
                (7, False),
                (int(c["mask"]), False),
                (7, True),
                (int(c["mask"]), True),
            ]:
                terms = set()
                for (n, b, q), keys in original.items():
                    if (n, b) not in frame.id:
                        continue
                    if any(
                        SOURCES[k[0]] & m and (not omit or k not in delta[a])
                        for k in keys
                    ):
                        terms.add((frame.id[n, b], "in" if q == "I" else "out"))
                if omit:
                    for (p, n, u, q), r in delta[a].items():
                        b = d.block[u]
                        if (
                            (n, b) in frame.id
                            and SOURCES[p] & m
                            and flags(q, r["vote"], r["half0"], r["half1"]) & 3
                        ):
                            terms.add((frame.id[n, b], "in" if q == "I" else "out"))
                plain = frame.closure.solve(terms)
                result = plain if plain.feasible else frame.closure.solve(terms, True)
                low, high, ways = frame.bounds(target, result)
                if before is None:
                    before = result
                core = d.core(target)
                states.append(
                    dict(
                        **tag,
                        mask=m,
                        omit=int(omit),
                        conflicts=len(plain.conflicts),
                        deferred=len(result.deferred),
                        ways=ways,
                        low=d.group(low | core),
                        high=d.group(high | core),
                        min_units=len(core | low),
                        max_units=len(core | high),
                    )
                )
                if not omit or m == 7:
                    original_id = original_id or states[-1]["low"]
                    ensure(
                        ways == 1 and states[-1]["low"] == original_id,
                        "different baseline",
                    )
                    continue
                ensure(ways > 1 and plain.feasible, "expected a feasible open choice")
                for i in frame.indices[target]:
                    if i in result.yes or i in result.no:
                        continue
                    n, b = frame.key[i]
                    effects.append(
                        dict(
                            **tag,
                            block=b,
                            was="in" if i in before.yes else "out",
                            units=",".join(sorted(d.blocks[b])),
                        )
                    )
                    for q in ("O", "I"):
                        for k in sorted(original.get((n, b, q), ())):
                            p, _, u, _ = k
                            r = delta[a].get(k)
                            record, num, v, ne, e, no, o = detail[k]
                            votes.append(
                                dict(
                                    **tag,
                                    block=b,
                                    question=q,
                                    panel=p,
                                    unit=u,
                                    record=record,
                                    role=category(d, n, a, q),
                                    n=num,
                                    vote=v,
                                    n0=ne,
                                    even=e,
                                    n1=no,
                                    odd=o,
                                    retained=int(bool(m & SOURCES[p])),
                                    after_n=r["n"] if r else num,
                                    after=r["vote"] if r else v,
                                    after0=r["half0"] if r else e,
                                    after1=r["half1"] if r else o,
                                )
                            )
    return {"states": states, "effects": effects, "votes": votes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    print(deliver(args.out or HOME / "witness", compute(), args.out is None))
