"""G91. How many member configurations on the 27 G88 targets extend jointly?"""

from collections import Counter, defaultdict

from .boundary_input import STUDY, Design
from .boundary_logic import Framework
from .early_decisions import source
from .systematics import ensure, rows

BASE = STUDY / "g88/results"
HOME = STUDY / "g91"
VERSION = "g20261229.91"


def problem():
    f = Framework(Design(), "working")
    (release,) = [
        r
        for r in rows(source(BASE, "options.tsv.gz"))
        if r["kind"] == "record" and r["least"] == "1"
    ]
    removed = set(release["released"].split(","))
    demands = set()
    for r in rows(source(BASE, "sources.tsv.gz")):
        n, b, a = r["term"].split("/")
        if set(r["records"].split(",")) - removed:
            demands.add((f.id[n, b], a))
    state = f.closure.solve(demands)
    ensure(
        state.feasible and len(state.requirements) == int(release["retained"]),
        "G88 conditions",
    )
    choices = defaultdict(dict)
    for r in rows(source(BASE, "variables.tsv.gz")):
        n, b = r["node"], r["block"]
        i = f.id[n, b]
        ensure(
            (int(r["record_min_yes"]), int(r["record_min_no"]))
            == (int(i in state.yes), int(i in state.no)),
            "G88 closure",
        )
        choices[n][b] = r["prior"]
    nodes = sorted(
        n
        for n, v in choices.items()
        if "?" not in v.values()
        and any(f.id[n, b] not in state.no and f.id[n, b] not in state.yes for b in v)
    )
    blocks = sorted(
        b
        for b in choices[nodes[0]]
        if f.id[nodes[0], b] not in state.yes and f.id[nodes[0], b] not in state.no
    )
    atoms = {}
    for n in nodes:
        ensure(f.bounds(n, state)[2] == 16, "different node width")
        for b in blocks:
            i = f.id[n, b]
            ensure(
                i not in state.no and i not in state.yes and len(f.d.blocks[b]) == 1,
                "not a free singleton",
            )
            atoms[i] = choices[n][b]
    ensure(len(nodes) == 27 and len(blocks) == 4, "scope mismatch")
    return f, state, nodes, blocks, atoms


def patterns(order, forbidden):
    def visit(j, chosen, bits):
        if j == len(order):
            yield bits
            return
        i = order[j]
        for vote in ("out", "in"):
            term = i, vote
            if chosen.isdisjoint(forbidden[term]):
                yield from visit(j + 1, chosen | {term}, bits + str(int(vote == "in")))

    return list(visit(0, set(), ""))


def assemble():
    from itertools import combinations
    from math import prod

    from .root_domains import witness
    from .systematics import tsv

    f, state, nodes, blocks, atoms = problem()
    g = f.closure
    hits = g.clash({(i, s) for i in atoms for s in ("in", "out")})
    prohibited = defaultdict(set)
    relations = []
    for ((i, a), (j, b)), (kind, x, y) in sorted(hits.items()):
        if i == j:
            continue
        n, m = f.key[i][0], f.key[j][0]
        ensure(f.key[i][1] == f.key[j][1], "interacting units need joint enumeration")
        prohibited[i, a].add((j, b))
        prohibited[j, b].add((i, a))

        def path(v, t):
            return ",".join("/".join(f.key[u]) for u in g.path(v, t))

        relations.append(
            {
                "node": n,
                "other": m,
                "block": f.key[i][1],
                "action": a,
                "other_action": b,
                "kind": kind,
                "path": path(i, x),
                "other_path": path(j, y),
            }
        )
    table = []
    sequences = []
    for z, block in enumerate(blocks):
        (unit,) = f.d.blocks[block]
        (record,) = [m for m in f.d.unit if f.d.unit[m] == unit]
        indices = [f.id[n, block] for n in nodes]
        options = patterns(indices, prohibited)
        prior = "".join(str(int(atoms[i] == "I")) for i in indices)
        for j, pattern in enumerate(options):
            positive = {i for i, v in zip(indices, pattern, strict=True) if v == "1"}
            fixed = state.yes.union(*(g.implied[i] for i in positive))
            witness(f, state, fixed)
            ensure(fixed & atoms.keys() == positive, "projected witness mismatch")
            table.append(
                {
                    "bit": z,
                    "block": block,
                    "unit": unit,
                    "record": record,
                    "option": j,
                    "bits": pattern,
                    "prior": int(pattern == prior),
                    "extension": len(fixed - state.yes),
                }
            )
        sequences.append(options)
    original = {i for i, v in atoms.items() if v == "I"}
    total = prod(map(len, sequences))
    compatible = all(
        all(
            (u, "in" if u in original else "out")
            not in prohibited[v, "in" if v in original else "out"]
            for u in atoms
        )
        for v in atoms
    )
    if compatible:
        fixed = state.yes.union(*(g.implied[i] for i in original))
        witness(f, state, fixed)
        ensure(fixed & atoms.keys() == original, "prior projection")
    singles, pairs = [], []
    for i, n in enumerate(nodes):
        counts = []
        for mask in range(16):
            amount = prod(
                sum(int(seq[i]) == (mask >> bit) & 1 for seq in seqs)
                for bit, seqs in enumerate(sequences)
            )
            counts.append(amount)
            prior = sum(
                1 << j for j, b in enumerate(blocks) if atoms[f.id[n, b]] == "I"
            )
            singles.append(
                {
                    "index": i,
                    "node": n,
                    "mask": mask,
                    "prior": int(mask == prior),
                    "count": amount,
                }
            )
        ensure(min(counts) > 0 and sum(counts) == total, "single marginal mismatch")
    for i, j in combinations(range(len(nodes)), 2):
        choices = [Counter((int(p[i]), int(p[j])) for p in seqs) for seqs in sequences]
        counts = {
            (a, b): prod(c[(a >> z) & 1, (b >> z) & 1] for z, c in enumerate(choices))
            for a in range(16)
            for b in range(16)
        }
        ensure(sum(counts.values()) == total, "pair total")
        good = next((a, b) for (a, b), v in counts.items() if v and a + b > 0)
        bad = next((f"{a},{b}" for (a, b), v in counts.items() if not v), "")
        pairs.append(
            {
                "node": nodes[i],
                "other": nodes[j],
                "possible": sum(v > 0 for v in counts.values()),
                "example": ",".join(map(str, good)),
                "impossible": bad,
                "counts": ",".join(map(str, counts.values())),
            }
        )
    summary = {
        "nodes": len(nodes),
        "units": len(blocks),
        "free": len(atoms),
        "naive": 1 << len(atoms),
        "joint": total,
        "prior": int(compatible),
        "implications": sum(r["kind"] == "excluded" for r in relations),
        "incompatible": sum(r["kind"] == "exclusive" for r in relations),
    }
    return {
        "summary.tsv": tsv([summary]),
        "patterns.tsv": tsv(table),
        "nodes.tsv": tsv(singles),
        "pairs": pairs,
        "relations": relations,
    }


if __name__ == "__main__":
    import argparse
    from pathlib import Path

    from .benchmark import deliver

    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
