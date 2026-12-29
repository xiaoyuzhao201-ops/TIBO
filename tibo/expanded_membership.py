"""G94. Exact projections of all newly optional blocks after material relaxation."""

import argparse
from collections import Counter, defaultdict
from itertools import product
from math import comb, prod
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .joint_membership import BASE, problem
from .joint_membership import HOME as SUB
from .systematics import ensure, rows, tsv

HOME = SUB.parent / "g94"
VERSION = "g20261229.94"


def assemble():
    frame, state, targets, blocks, part = problem()
    g = frame.closure
    domain = defaultdict(set)
    by = defaultdict(set)
    original = {}
    for r in rows(source(BASE, "variables.tsv.gz")):
        n, b = r["node"], r["block"]
        i = frame.id[n, b]
        if i in state.yes or i in state.no:
            ensure(
                (int(r["demand_min_yes"]), int(r["demand_min_no"]))
                == (int(i in state.yes), int(i in state.no)),
                "fixed disagreement",
            )
            continue
        for pred in g.implied[i] - state.yes:
            by[pred].add(i)
        if r["demand_min_yes"] == "1" or r["demand_min_no"] == "1":
            domain[b].add(i)
            original[i] = r["demand_min_yes"] == "1"
    scope = set(original)
    ensure(part.keys() <= scope and len(scope) == 2364, "G91 embedding")
    relations = []
    units = []
    groups = []
    outcomes = []
    labels = {
        b: {
            r["bits"]: int(r["option"])
            for r in rows(source(SUB / "results", "patterns.tsv"))
            if r["block"] == b
        }
        for b in blocks
    }

    def add(i, j, kind):
        n, b = frame.key[i]
        m, c = frame.key[j]
        relations.append(
            {"node": n, "block": b, "relation": kind, "other_node": m, "other_block": c}
        )

    for b, indices in sorted(domain.items()):
        sizes = Counter()
        implications = collisions = 0
        forced = {v for v in indices if original[v]}
        restored = 0
        for i in [None, *sorted(indices)]:
            required = g.implied[i] - state.yes if i is not None else set()
            visible = required & scope
            ensure(visible <= indices, "cross-block effect within target set")
            if i is not None:
                blocked = set()
                for v in required:
                    if v in g.mutex:
                        for x in g.mutex[v] - {v}:
                            blocked.update(by.get(x, ()))
                ensure(
                    (blocked & scope) <= indices
                    and (blocked & indices) == indices - visible - (by[i] & indices),
                    "non-chain restriction",
                )
                implications += len(visible) - 1
                collisions += len(blocked & indices)
                for j in sorted(blocked - scope):
                    add(i, j, "exclusive")
                for j in sorted(by[i] - scope):
                    add(i, j, "required_by")
                for j in sorted(required - scope):
                    add(i, j, "requires")
            seen = (
                "".join(str(int(frame.id[n, b] in visible)) for n in targets)
                if b in labels
                else ""
            )
            option = labels[b][seen] if seen else ""
            sizes[option] += 1
            restored += int(visible == forced)
            outcomes.append(
                {
                    "block": b,
                    "deepest": frame.key[i][0] if i is not None else "",
                    "selected": ",".join(sorted(frame.key[v][0] for v in visible)),
                    "outside": len(required - scope),
                    "option": option,
                    "original": int(visible == forced),
                }
            )
        ensure(
            restored == 1
            and collisions % 2 == 0
            and implications + collisions // 2 == comb(len(indices), 2),
            "incomplete constraints",
        )
        (unit,) = frame.d.blocks[b]
        (record,) = [m for m, u in frame.d.unit.items() if u == unit]
        groups.append(
            {
                "block": b,
                "unit": unit,
                "record": record,
                "variables": len(indices),
                "original_in": len(forced),
                "implications": implications,
                "exclusive": collisions // 2,
                "options": len(indices) + 1,
            }
        )
        ensure(
            set(sizes) == (set(labels[b].values()) if b in labels else {""}),
            "missing G91 option",
        )
        units.append(sizes)
    total = prod(len(d) + 1 for d in domain.values())
    histogram = Counter(
        prod(weights) for weights in product(*(s.values() for s in units))
    )
    ensure(
        sum(k * v for k, v in histogram.items()) == total,
        "outside extensions do not sum",
    )
    (archive,) = rows(source(SUB / "results", "summary.tsv"))
    ensure(sum(histogram.values()) == int(archive["joint"]), "G91 extent")
    prior = {
        r["block"]: int(r["option"])
        for r in rows(source(SUB / "results", "patterns.tsv"))
        if r["prior"] == "1"
    }
    counts = Counter(r["relation"] for r in relations)
    cross = [r for r in relations if r["block"] != r["other_block"]]
    summary = dict(
        variables=len(scope),
        nodes=len({frame.key[i][0] for i in scope}),
        blocks=len(domain),
        joint=total,
        projected=sum(histogram.values()),
        min_extension=min(histogram),
        max_extension=max(histogram),
        prior_extension=prod(
            s[prior.get(b, "")] for b, s in zip(sorted(domain), units, strict=True)
        ),
        **counts,
        cross=len(cross),
        external_blocks=len({r["other_block"] for r in cross}),
    )
    return {
        "summary.tsv": tsv([summary]),
        "blocks.tsv": tsv(groups),
        "patterns": outcomes,
        "boundary": relations,
        "histogram.tsv": tsv(
            [
                {"extensions": k, "configurations": v}
                for k, v in sorted(histogram.items())
            ]
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
