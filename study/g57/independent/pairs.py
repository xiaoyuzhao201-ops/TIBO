"""G57. Fix newly mobile blocks one location at a time and jointly."""

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction
from itertools import product
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read
from study.g40.constraints.storage import Tables, destination
from study.g42.independent.compare import fixed, parse
from study.g42.independent.positions import TREATMENTS, labels
from study.g42.independent.scores import solve
from study.g51.independent.replay import graph, newick
from tibo.study_removal_witness import spread, trace

from .audit import HERE, PRIMARY
from .geometry import chains_of, recover

KEYS = ("tbu58aeca9b70144b22845b", "tbuc596ab43cf23829a536d")


def cumulative(study):
    main = study / "g57/results"
    for name in ("full.tsv.gz", "primary.tsv"):
        local = Counter(tuple(r.values()) for r in read(HERE / name))
        reference = Counter(tuple(r.values())[:9] for r in read(main / name))
        check(local == reference, ("G57 main table mismatch", name))
    profiles = defaultdict(Counter)
    for r in read(HERE / "full.tsv.gz"):
        key = tuple(
            r[x]
            for x in ("layer", "representative", "mode", "treatment", "root", "cost")
        )
        profiles[key][int(r["score"]), r["optima"]] += int(r["placements"])
    counts = Counter()
    for r in read(HERE / "index.tsv.gz"):
        if r["anchor"]:
            counts[r["layer"], r["representative"], r["policy"]] += 1
    changes = defaultdict(Counter)
    observed = set()
    for (layer, a, kind, t, root, cost), freq in profiles.items():
        old = profiles[layer, "", kind, t, root, cost]
        if old.keys() != freq.keys():
            code = "answers"
            if (t, root, cost) == PRIMARY:
                observed.add((layer, a))
        elif any(old[k] * freq.total() != freq[k] * old.total() for k in old):
            code = "frequency"
        elif old.total() != freq.total():
            code = "number"
        else:
            code = "equal"
        for policy in ("split", "split_deferred"):
            n = counts[layer, a, policy]
            if n:
                changes[layer, policy, kind, t, root, cost][code] += n
    check(observed == {("strict", a) for a in KEYS}, "unexpected primary alteration")
    stats = [
        (*key, c.total(), c["equal"], c["number"], c["frequency"], c["answers"])
        for key, c in sorted(changes.items())
    ]
    return profiles, stats


def status(options, node, chains):
    seen = {node in chains[p] for p in options}
    return "in" if seen == {True} else "out" if seen == {False} else "open"


def removed(study, refs):
    dropped = defaultdict(set)
    for row in read(study / "g54/scores/blocks.tsv.gz"):
        if row["anchor"] not in refs or row["layer"] != "strict":
            continue
        before, after = int(row["before"]), int(row["after"])
        for bit, term in ((1, "in"), (2, "out")):
            if before & bit and not after & bit:
                dropped[row["anchor"]].add((row["node"], row["block"], term))
    return dropped


def links(frame, base, altered, terms):
    chains = chains_of(base)
    origins = {x: spread(frame, [x]) for x in terms}
    output = []
    for b, opts in base.choices.items():
        for k in base.nodes:
            previous = status(opts, k, chains)
            now = status(altered.choices[b], k, chains)
            if previous == now:
                continue
            check(
                previous in ("in", "out") and now == "open", "not a released variable"
            )
            target = k, b, previous
            evidence = [
                (x, trace(path, target))
                for x, path in sorted(origins.items())
                if target in path
            ]
            check(evidence, "no release cause")
            for term, path in evidence:
                output.append(
                    (
                        k,
                        b,
                        previous,
                        now,
                        *term,
                        int(term == target),
                        len(path) - 1,
                        ",".join("/".join(x) for x in path),
                    )
                )
    return output


def matrices(base, changed):
    active = sorted(k for k, opts in base.choices.items() if opts != changed.choices[k])
    check(active, "no altered positions")
    result = []
    for k in active:
        opts = base.choices[k]
        check(
            len(opts) == 1 and opts[0] in changed.choices[k],
            "position not newly mobile",
        )
        result.append((opts[0], *(x for x in changed.choices[k] if x != opts[0])))
    for selector in product(*(range(len(r)) for r in result)):
        point = {k: seq[i] for k, seq, i in zip(active, result, selector, strict=True)}
        options = changed.choices.copy()
        for b, owner in point.items():
            options[b] = (owner,)
        yield selector, point, replace(changed, choices=options)


def decompose(measured):
    zero = (0,) * len(next(iter(measured)))
    before = measured[zero]
    for pick, answer in measured.items():
        single = [
            measured[tuple(code if j == i else 0 for j, code in enumerate(pick))]
            for i in range(len(pick))
        ]
        delta = tuple(x - y for x, y in zip(answer, before))
        rem = tuple(
            d - sum(x[k] - before[k] for x in single) for k, d in enumerate(delta)
        )
        yield pick, answer, delta, rem


def pair(a, origin, case, observations, profiles):
    fixed_points, controls, trees = [], [], []
    received = Counter()
    answers = {}
    for i, (selector, position, restricted) in enumerate(matrices(origin, case)):
        for t in TREATMENTS:
            spectrum, witnesses, _, _ = solve(restricted, observations[t])
            total = 0
            for k, n in sorted(spectrum.items()):
                root, cost, score, optima = k
                controls.append((a, i, t, *k, n))
                received[t, *k] += n
                if (t, root, cost) != PRIMARY:
                    continue
                check("|" not in optima and not total, "primary not constant")
                total += n
                x, g, loss = map(int, optima.split(","))
                check(x == 0 and score == g + loss, "primary score")
                answers[selector] = (score, g, loss)
                layout = witnesses[k]
                tree = graph(restricted, layout)
                text = newick(tree)
                check(
                    parse(text) == tree
                    and fixed(tree, observations[t], cost)[root]
                    == (str(score), optima),
                    "direct check",
                )
                trees.append((a, i, text))
            if t == "native":
                check(total == restricted.total == origin.total, "incomplete choices")
        fixed_points.append(
            (
                a,
                i,
                ",".join(map(str, selector)),
                ",".join(f"{k}={p}" for k, p in sorted(position.items())),
                restricted.total,
                Fraction(restricted.total, case.total),
            )
        )
    output = [
        (*row, *answer, *delta, *residual)
        for row, (_, answer, delta, residual) in zip(
            fixed_points, decompose(answers), strict=True
        )
    ]
    target = Counter()
    for (layer, rep, kind, t, root, cost), freq in profiles.items():
        if (layer, rep, kind) != ("strict", a, "complete"):
            continue
        for (score, optima), n in freq.items():
            target[t, root, cost, score, optima] += n
    check(target == received, "paired settings do not cover full table")
    return output, controls, trees


def run(study, chen, out):
    destination(out)
    files = Tables(HERE, out)
    profiles, summary = cumulative(study)
    files.table(
        "differences.tsv",
        "layer policy mode treatment root cost anchors equal number frequency answers",
        summary,
    )
    if chen is None:
        return
    observed = labels(study, chen)
    classes = {}
    for layer, index, families in recover(study):
        if layer == "strict":
            classes = {f.representative: f for f in families}
    base = classes[""].shape
    removed_terms = removed(study, KEYS)
    whole = baseline(Universe(study), "strict")[0]
    matrices_, controls, trees, proofs = [], [], [], []
    for a in KEYS:
        family = classes[a]
        check(not family.stages and len(family.regions) == 1, "coupled affected case")
        shape = family.shape
        proofs.extend(
            (a, *r) for r in links(whole.frame, base, shape, removed_terms[a])
        )
        table, values, witnesses = pair(a, base, shape, observed, profiles)
        matrices_.extend(table)
        controls.extend(values)
        trees.extend(witnesses)
    files.table(
        "origins.tsv",
        "anchor node block before after cause_node cause_block action direct steps path",
        proofs,
    )
    files.table(
        "pairs.tsv",
        "anchor part selector points placements fraction score gains losses delta_score delta_gains delta_losses interaction_score interaction_gains interaction_losses",
        matrices_,
    )
    files.table(
        "controls.tsv.gz",
        "anchor part treatment root cost score optima placements",
        controls,
    )
    files.table("pair_trees.tsv.gz", "anchor part newick", trees)
    files.table("pairs_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--chen", type=Path)
    a = p.parse_args()
    run(a.study, a.chen, a.out)
