"""G36 profiles on the exact shared material in historical Kew tree releases."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path

from .benchmark import deliver
from .early_counts import (
    CELLS,
    COLUMNS,
    G34,
    GENES,
    HOME,
    MODES,
    SIGNALS,
    VERSIONS,
    WORDS,
    Questions,
    source_tables,
    versions,
)
from .grass_counts import margins, unpack
from .quartet_rows import direction, distances, encode, integers, leaves
from .registry import verify_files
from .systematics import dump, ensure, rows
from .window_counts import exact

VERSION = "g20261227.36"
RESULTS = HOME / "results"
EXAMPLE = "g33-e951c44c1b2590d269b8"
DECIDED = frozenset(SIGNALS[:3])


def opposed(first, second):
    return first in DECIDED and second in DECIDED and first != second


def contrast(old, now, usable):
    if not usable:
        return "missing"
    if old:
        return "retained" if now else "lost"
    return "new" if now else "not_opposed"


def match(early, k3, k4):
    if not opposed(k3, k4):
        return "not_compared"
    if early not in DECIDED:
        return "undecided"
    return "3.0" if early == k3 else "4.0" if early == k4 else "other"


def parse_all(q):
    verify_files(CELLS, ("windows.tsv.gz", "summary.json"))
    visible = {(r["band"], r["gene"], r["test"]): r for r in rows(HOME / "presence/visible.tsv.gz")}
    order = {k: i for i, k in enumerate(GENES)}
    seen = set()
    joint = {}
    panels = defaultdict(list)
    data = []
    for r in rows(CELLS / "windows.tsv.gz"):
        mode, gene, test = r["mode"], r["gene"], r["test"]
        key = (mode, gene, test)
        ensure(test in q.original and gene in order and key not in seen, "invalid joint key")
        seen.add(key)
        sources = versions(mode)
        cells = unpack(dict(cells=r["counts"], **{c: r[c] for c in COLUMNS}), len(sources))
        if not mode.endswith("x"):
            z = visible.pop(key)
            ensure((z["state"] == "no_tree") == bool(r["missing"]), "missing-file flag differs")
            ensure(r["missing"] or all(r[k] == z[k] for k in COLUMNS), "visible groups differ")
        if not cells:
            continue
        ensure(not r["missing"], "measured quartet without a tree")
        joint[key] = cells
        for v, values in zip(sources, margins(cells, len(sources)), strict=True):
            panels[mode, test, v].append((order[gene], values))
            data.append(
                dict(
                    mode=mode,
                    gene=gene,
                    test=test,
                    version=v,
                    **dict(zip(SIGNALS, values)),
                    n=sum(values),
                )
            )
    ensure(
        not visible and len(seen) == len(MODES) * len(GENES) * len(q.original), "incomplete joint grid"
    )
    return panels, data, joint


def profile(q, panels):
    profiles = {}
    comparisons = []
    sensitivity = []
    for mode, test in product(MODES, q.original):
        base = q.original[test]
        prior = base["M_opposed"] == "1"
        ensure(prior == opposed(base["M_right"], base["M_left"]), "wrong paired reference")
        votes = {v: exact(panels[mode, test, v]) for v in versions(mode)}
        usable = {z[0]["usable"] for z in votes.values()}
        sizes = {sum(sum(c) for _, c in panels[mode, test, v]) for v in votes}
        ensure(len(usable) == len(sizes) == 1, "mismatched scope")
        count = usable.pop()
        signals = {v: p[0]["vote"] for v, p in votes.items()}
        k3, k4 = signals["3.0"], signals["4.0"]
        changes = opposed(k3, k4)
        comparisons.append(
            dict(
                mode=mode,
                test=test,
                primary=base["primary"],
                zones=base["zones"],
                M3=base["M_right"],
                M4=base["M_left"],
                M_opposed=int(prior),
                usable=count,
                choices=sizes.pop(),
                **{"k" + v[0]: signals.get(v, "") for v in VERSIONS},
                opposed=int(changes),
                status=contrast(prior, changes, count),
                **{
                    "match" + v[0]: match(signals[v], k3, k4) if v in signals else ""
                    for v in VERSIONS[:2]
                },
            )
        )
        for v, details in votes.items():
            p, means, minima = details
            profiles[mode, test, v] = (dict(mode=mode, test=test, version=v, **p), means, minima)
            if mode.endswith("x"):
                prev, old_means, old_minima = profiles[mode[:-1], test, v]
                sensitivity.append(
                    {
                        "mode": mode,
                        "test": test,
                        "version": v,
                        "full": prev["vote"],
                        "withdrawn": p["vote"],
                        "lost_genes": prev["usable"] - p["usable"],
                        "vote_changed": int(prev["vote"] != p["vote"]),
                        "half_changed": int(any(prev[h] != p[h] for h in ("half0", "half1"))),
                        "xz_changed": int(old_means.get("xz") != means.get("xz")),
                        "profile_changed": int(old_means != means),
                        "minima_changed": int(old_minima != minima),
                    }
                )
    return [v[0] for v in profiles.values()], comparisons, sensitivity


def restrict(q, pack, mode, test):
    """Return material IDs by role before the individual quartet is selected."""
    sources = versions(mode)
    active = q.matrix[test]
    common = (1 << len(q.tips)) - 1
    if mode.endswith("x"):
        common &= ~q.changed
    for v in sources:
        t = integers(pack[v][0], q.ids)
        common &= sum(1 << i for i in leaves(t))
    return tuple(q.values(arm & common) for arm in active)


def witness(q, pack, mode, combination):
    ensure(len(set(combination)) == 4, "four distinct tips required")
    ids = {str(k).encode("ascii"): k for k in combination}
    answer = {}
    word = ""
    for v in versions(mode):
        t = integers(pack[v][0], ids)
        ensure(leaves(t) == set(combination), "not present in all trees")
        index = direction(distances(t), *combination)
        answer[v] = {"tree": encode(t), "direction": SIGNALS[index]}
        word += WORDS[index]
    return word, answer


def demonstrate(q, joint):
    """Retain the four induced, unsplit trees and the original IDs of every focal quartet."""
    records = []
    for gene, pack in source_tables():
        cells = joint.get(("1234", gene, EXAMPLE), {})
        if not cells:
            continue
        arms = restrict(q, pack, "1234", EXAMPLE)
        ensure(prod(map(len, arms)) == sum(cells.values()), "wrong example material count")
        totals = Counter()
        for combination in product(*arms):
            word, answer = witness(q, pack, "1234", combination)
            totals[word] += 1
            records.append(
                dict(
                    gene=gene,
                    test=EXAMPLE,
                    **dict(zip(COLUMNS, combination, strict=True)),
                    word=word,
                    **{k + "_run": q.pairs[t]["runs"] for k, t in zip(COLUMNS, combination)},
                    **{"tree" + v[0]: answer[v]["tree"] for v in VERSIONS},
                )
            )
        ensure(totals == cells, "four-point reconstruction differs")
    return records


def summaries(comparisons, sensitivity):
    result = {}
    for mode in MODES:
        data = [r for r in comparisons if r["mode"] == mode]
        old = [r for r in data if r["M_opposed"]]
        paired = [r for r in data if r["opposed"]]
        checks = [r for r in sensitivity if r["mode"] == mode]
        result[mode] = {
            "tests": len(data),
            "measured": sum(bool(r["usable"]) for r in data),
            "old_opposed": len(old),
            "old_by_status": dict(Counter(r["status"] for r in old)),
            "all_by_status": dict(Counter(r["status"] for r in data)),
            "early": {v: dict(Counter(r["match" + v[0]] for r in paired)) for v in versions(mode)[:-2]},
            "withdrawal_changed_tests": {
                k: len({r["test"] for r in checks if r[k]})
                for k in (
                    "lost_genes",
                    "vote_changed",
                    "half_changed",
                    "xz_changed",
                    "profile_changed",
                    "minima_changed",
                )
            }
            if checks
            else None,
        }
    return result


def shared_sets(q, joint):
    """Inclusion-exclusion by exact test set within each locus, with and without fixed roles.

    A role assignment in the first question gives every unordered quartet exactly once.
    Since roles in a question are disjoint, each later question has at most one
    permutation of this assignment for a given quartet.
    """
    by_gene = defaultdict(list)
    for mode, gene, test in joint:
        if mode in ("1234", "1234x"):
            by_gene[mode, gene].append(test)
    answer = []
    for gene, pack in source_tables():
        if ("1234", gene) not in by_gene:
            continue
        common = (1 << len(q.tips)) - 1
        for raw, _ in pack.values():
            common &= sum(1 << i for i in leaves(integers(raw, q.ids)))
        for mode in ("1234", "1234x"):
            active = common if mode == "1234" else common & ~q.changed
            arms = {k: tuple(x & active for x in q.matrix[k]) for k in sorted(by_gene[mode, gene])}
            ensure(len(arms) <= 3, "four-release coverage exceeds registration")
            for key, a in arms.items():
                ensure(
                    prod(x.bit_count() for x in a) == sum(joint[mode, gene, key].values()),
                    "wrong joint coverage",
                )
            for style in ("ordered", "unordered"):
                exclusive = {}
                for n in range(len(arms), 0, -1):
                    for group in combinations(arms, n):
                        slices = [arms[group[0]]]
                        for other in group[1:]:
                            orders = (
                                [arms[other]] if style == "ordered" else list(permutations(arms[other]))
                            )
                            slices = [
                                b
                                for a in slices
                                for other_order in orders
                                if all(b := tuple(x & y for x, y in zip(a, other_order)))
                            ]
                        count = sum(prod(k.bit_count() for k in s) for s in slices)
                        used = sum(v for t, v in exclusive.items() if set(group) < set(t))
                        ensure(count >= used, "overlapping test multiplicity")
                        if count > used:
                            exclusive[group] = count - used
                            answer.append(
                                {
                                    "mode": mode,
                                    "gene": gene,
                                    "identity": style,
                                    "tests": ",".join(group),
                                    "n": count - used,
                                }
                            )
                ensure(
                    sum(len(t) * v for t, v in exclusive.items())
                    == sum(sum(joint[mode, gene, k].values()) for k in arms),
                    "lost reused choices",
                )
    return answer


def compute():
    q = Questions()
    panels, data, joint = parse_all(q)
    votes, comparisons, sensitivity = profile(q, panels)
    summary = summaries(comparisons, sensitivity)
    ctx = list(rows(G34 / "results/contexts.tsv"))
    ensure(len(ctx) == 57 and {r["test"] for r in ctx} == q.original.keys(), "lost question contexts")
    return {
        "contexts": ctx,
        "margins": data,
        "profiles": votes,
        "comparison": comparisons,
        "sensitivity": sensitivity,
        "example": demonstrate(q, joint),
        "reuse": shared_sets(q, joint),
        "summary.json": dump({"edition": VERSION, "results": summary}),
    }


def run(out=RESULTS, verify=True):
    return deliver(out, compute(), verify)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, help="write files to a new folder")
    args = p.parse_args()
    print(run(args.out or RESULTS, args.out is None))
