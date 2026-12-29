"""Enumerate representative placements; optimize every fixed tree separately."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import prod

from study.g40.constraints.history import check

from .positions import reduction

ROOTS = ("0", "1", "free")
COSTS = ((1, 1), (2, 1), (1, 2))


def frontier(pairs):
    """Prune dominated vectors only. All gains and losses have positive cost."""
    result = []
    for gain, loss in sorted(set(pairs)):
        if not result or result[-1][1] > loss:
            result.append((gain, loss))
    return tuple(result)


@lru_cache(maxsize=8192)
def message(zero, one, children):
    # Conditional costs at an internal node. A block places its observed
    # units directly here, with a separate edge for each unit.
    out = []
    for parent in (0, 1):
        values = ((0, zero),) if parent else ((one, 0),)
        for child in children:
            reached = frontier(
                (
                    a + int(parent == 0 and state == 1),
                    b + int(parent == 1 and state == 0),
                )
                for state in (0, 1)
                for a, b in child[state]
            )
            values = frontier(
                (g + x, loss + y) for g, loss in values for x, y in reached
            )
        out.append(values)
    return tuple(out)


def render(vectors):
    return "|".join(",".join(map(str, v)) for v in sorted(set(vectors)))


@lru_cache(maxsize=1024)
def select(out):
    result = {}
    for root in ROOTS:
        choose = (0, 1) if root == "free" else (int(root),)
        for a, b in COSTS:
            opt = defaultdict(set)
            for r in choose:
                for g, loss in out[r]:
                    opt[a * g + b * loss].add((r, g, loss))
            score = min(opt)
            result[root, f"{a}:{b}"] = (score, render(opt[score]))
    return result


def data(shape, obs, states):
    counts = defaultdict(Counter)
    for x, k in shape.anchors.items():
        if x in obs:
            counts[k][obs[x]] += 1
    check(
        len(obs)
        == sum(sum(t.values()) for t in counts.values())
        + sum(map(len, states.values())),
        "unplaced observations",
    )
    return counts


def signature(shape, counts, states):
    """Canonical integer input for the independent C++ check."""
    number = {k: i for i, k in enumerate(shape.nodes)}
    active = [b for b, v in states.items() if v]
    lines = [f"{len(shape.nodes)} {len(active)}"]
    for k in shape.nodes:
        lines.append(f"{number.get(shape.parent[k], -1)} {counts[k][0]} {counts[k][1]}")
    for b in active:
        v = states[b]
        entries = [
            v.count(0),
            v.count(1),
            len(shape.choices[b]),
            *(number[k] for k in shape.choices[b]),
        ]
        lines.append(" ".join(map(str, entries)))
    return "\n".join(lines) + "\n"


def solve(shape, obs):
    choices, states = reduction(shape, obs)
    total = prod(len(shape.choices[b]) for b, s in states.items() if s)
    factor = prod(len(shape.choices[b]) for b, s in states.items() if not s)
    compressed = prod(map(len, choices.values()))
    check(
        total * factor == shape.total
        and all(sum(w for _, w in choices[b]) == len(shape.choices[b]) for b in states),
        "bad multiplicities",
    )
    if not obs:
        return Counter(), {}, (total, factor, compressed), None
    fixed = data(shape, obs, states)
    payload = signature(shape, fixed, states)
    children = defaultdict(list)
    for k, p in shape.parent.items():
        children[p].append(k)
    blocks = tuple(states)
    spectrum = Counter()
    witnesses = {}
    for selected in product(*(choices[b] for b in blocks)):
        weight = prod(w for _, w in selected)
        leaves = defaultdict(Counter)
        for b, (node, _) in zip(blocks, selected):
            leaves[node].update(states[b])
        scores = {}
        for k in reversed(shape.nodes):
            z = fixed[k][0] + leaves[k][0]
            o = fixed[k][1] + leaves[k][1]
            scores[k] = message(z, o, tuple(scores[c] for c in children[k]))
        for setting, answer in select(scores[shape.nodes[0]]).items():
            key = (*setting, *answer)
            spectrum[key] += weight
            if key not in witnesses:
                witness = {b: node for b, (node, _) in zip(blocks, selected)}
                shape.check_assignment(witness)
                witnesses[key] = witness
    check(
        all(
            sum(v for key, v in spectrum.items() if key[:2] == (r, f"{a}:{b}"))
            == shape.total
            for r in ROOTS
            for a, b in COSTS
        ),
        "different total",
    )
    return spectrum, witnesses, (total, factor, compressed), payload


def brute(binary, payload):
    import subprocess

    out = subprocess.run(
        [str(binary)], input=payload, text=True, capture_output=True, check=True
    )
    answers = Counter()
    for line in out.stdout.splitlines():
        cost, mask, count = map(int, line.split())
        key = (
            cost,
            render((0, i, cost - i) for i in range(mask.bit_length()) if mask >> i & 1),
        )
        answers[key] += count
    return answers
