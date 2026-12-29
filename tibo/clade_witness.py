"""G72. Trace each earlier survivor's loss to its original forcing terms and sampled records."""

import argparse
from collections import defaultdict
from pathlib import Path

from .benchmark import deliver
from .boundary_input import LAYERS, SOURCES, Design
from .boundary_logic import Framework
from .boundary_scores import read_profiles
from .clade_effects import EFFECTS, decision, grade, replacements
from .clade_paths import HOME, RESULTS, SCORES, design
from .early_decisions import source
from .role_witness import forcing
from .systematics import ensure, rows


def mode(remaining, new):
    if min(remaining) == 0:
        ensure(new[0] == 0, "vote without a reference side")
        return "empty_role"
    if new[0] == 0:
        return "no_joint_marker"
    if min(new[2], new[4]) < 2:
        return "short_half"
    return "measured"


def counts(d, n, p, q, loss):
    left, right, c = d.arms(n, p)
    if q == "I":
        parts = (left, right, c)
    else:
        ref = set(d.registered[SOURCES[p][0]].values())
        a = left + right
        parts = (a, c, ref.difference(a, c))
    return tuple(len(set(t) - loss) for t in parts)


def compute(scores=SCORES, effects=EFFECTS, results=RESULTS):
    d = Design()
    clades, actions, plans = design(d)
    meta = {r["clade"]: r for r in clades}
    by_tips = {
        (r["panel"], r["action"]): set(map(int, filter(None, r["tips"].split(","))))
        for r in actions
    }
    cases = defaultdict(list)
    for r in rows(source(results, "counterexamples.tsv")):
        ensure(r["state"] == "lost", "unexpected replacement of a unique group")
        cases[r["layer"], r["clade"]].append(r["node"])
    wanted = {c for l, c in cases}
    relevant = {(p, meta[c][p]) for c in wanted for p in SOURCES}
    deltas = defaultdict(list)
    for r in rows(source(effects, "blocks.tsv.gz")):
        if r["clade"] in wanted and r["altered"] == "1":
            deltas[r["clade"]].append(
                (r["node"], r["block"], r["question"], bool(int(r["after"])))
            )
    before = {}
    active = defaultdict(set)
    for n, p, q, u, record, _, *v in read_profiles():
        if decision(q, v):
            key = p, n, u, q
            before[key] = (record, tuple(v))
            active[n, d.block[u], q].add(key)
    after = defaultdict(dict)
    for r, index, _ in replacements(d, plans, scores):
        pair = r["panel"], index
        if pair not in relevant:
            continue
        key = tuple(r[k] for k in ("panel", "node", "unit", "question"))
        if key in before:
            after[pair][key] = grade(r)
    output = defaultdict(list)
    for layer in LAYERS:
        f = Framework(d, layer)
        origin = {
            (f.id[n, b], "in" if q == "I" else "out"): keys
            for (n, b, q), keys in active.items()
            if (n, b) in f.id
        }
        base = f.closure.solve(origin, True)
        for (l, c), nodes in sorted(cases.items()):
            if l != layer:
                continue
            terms = set(origin)
            for n, b, q, gain in deltas[c]:
                if (n, b) not in f.id:
                    continue
                lit = f.id[n, b], "in" if q == "I" else "out"
                ensure((lit in terms) != gain, "bad change")
                if gain:
                    terms.add(lit)
                else:
                    terms.remove(lit)
            plain = f.closure.solve(terms)
            current = plain if plain.feasible else f.closure.solve(terms, True)
            info = meta[c]
            for node in sorted(nodes):
                key = {"layer": l, "node": node, "clade": c}
                low, high, ways = f.bounds(node, current)
                core = d.core(node)
                ensure(ways > 1, "old survivor is still unique")
                free = 0
                union = set()
                for i in f.indices[node]:
                    if i in current.yes or i in current.no:
                        continue
                    _, block = f.key[i]
                    free += 1
                    for term in sorted(forcing(f, base, i)):
                        n, b, action = f.literals(term)
                        q = "I" if action == "in" else "O"
                        ensure(
                            term not in current.requirements, "old demand still active"
                        )
                        tag = dict(
                            **key,
                            block=block,
                            was="in" if i in base.yes else "out",
                            units=",".join(sorted(d.blocks[block])),
                            cause=n,
                            cause_block=b,
                            question=q,
                        )
                        modes = set()
                        for profile in sorted(origin[term]):
                            p, _, u, _ = profile
                            entry = (p, info[p])
                            rec, old = before[profile]
                            new = after[entry].get(profile, old)
                            lost = by_tips[entry]
                            left = counts(d, n, p, q, lost)
                            passed = decision(q, new)
                            ensure(
                                not passed or term in current.deferred,
                                "lost demand has a surviving vote",
                            )
                            reason = mode(left, new)
                            modes.add(reason)
                            output["votes"].append(
                                dict(
                                    **tag,
                                    panel=p,
                                    unit=u,
                                    record=rec,
                                    withdrawn=",".join(map(str, sorted(lost))),
                                    remaining=",".join(map(str, left)),
                                    n=old[0],
                                    vote=old[1],
                                    n0=old[2],
                                    half0=old[3],
                                    n1=old[4],
                                    half1=old[5],
                                    after_n=new[0],
                                    after=new[1],
                                    after_n0=new[2],
                                    after0=new[3],
                                    after_n1=new[4],
                                    after1=new[5],
                                    passes=passed,
                                    coverage=reason,
                                )
                            )
                        if term in current.deferred:
                            modes.add("deferred")
                        union.update(modes)
                        output["causes"].append(
                            dict(**tag, coverage=",".join(sorted(modes)))
                        )
                ensure(free and union, "missing explanation")
                output["states"].append(
                    dict(
                        **key,
                        kew=info["kew"],
                        hard=int(plain.feasible),
                        conflicts=len(plain.conflicts),
                        deferred=len(current.deferred),
                        ways=ways,
                        free=free,
                        min_units=len(low | core),
                        max_units=len(high | core),
                        low=d.group(low | core),
                        high=d.group(high | core),
                        coverage=",".join(sorted(union)),
                    )
                )
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("scores", "effects", "results"):
        p.add_argument("--" + name, type=Path, default=HOME / name)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(
        deliver(
            a.out or HOME / "witness",
            compute(a.scores, a.effects, a.results),
            a.out is None,
        )
    )
