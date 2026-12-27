"""Audit reuse under permutations of the same four sets, without changing the filters."""

from collections import Counter, defaultdict

from .benchmark import deliver
from .kew3 import META, bridge
from .kew_layers import PRIMARY
from .kew_prior import COLUMNS, HOME, INPUTS, RESULTS, VERSION, expand, sha
from .kew_votes import Tapes, collect
from .systematics import dump, ensure, rows, tsv
from .window_counts import SIDES

REUSE = HOME / "reuse"


def order(arms):
    """Canonical arm 0 contains the smallest anchor. A resolved count is indexed by the arm paired to 0."""
    groups = [arms[c] for c in COLUMNS]
    ensure(
        all(groups) and len(set().union(*groups)) == sum(map(len, groups)),
        "expected four disjoint sets",
    )
    permutation = sorted(range(4), key=lambda i: min(groups[i]))
    partner = permutation[0]
    # The involutions for XZ/YD, XY/ZD and XD/ZY are XOR by 1, 2 and 3.
    indexes = [(partner ^ j) - 1 for j in permutation[1:]]
    ensure(set(indexes) == {0, 1, 2}, "ambiguous split")
    signature = sha("|".join(",".join(map(str, sorted(groups[i]))) for i in permutation))
    transform = (*permutation, *(j + 4 for j in indexes), 7)
    return signature, transform


def permute(cell, positions):
    return tuple(cell[i] for i in positions)


def inventory(folder=INPUTS):
    all_tips = set(bridge().values())
    for r in rows(folder / "matrix.tsv.gz"):
        arms = expand(r, all_tips)
        key, seq = order(arms)
        singletons = frozenset(next(iter(v)) for v in arms.values() if len(v) == 1)
        yield r["test"], (key, seq, singletons)


def proof(groups, refs, tapes):
    checked = 0
    for keys in groups.values():
        if len(keys) < 2:
            continue
        for s in SIDES:
            for joint in (False, True):
                first = keys[0]
                original = [permute(v, refs[first][1]) for v in tapes.cells(first, s, joint)]
                for t in keys[1:]:
                    ensure(
                        [permute(v, refs[t][1]) for v in tapes.cells(t, s, joint)] == original,
                        "reordered cells disagree",
                    )
                    checked += len(original)
    return checked


def joined(ids):
    return ",".join(map(str, sorted(ids)))


def reuse(trials=None, folder=REUSE, verify=True):
    scope, panels, _, meta = collect()
    refs = dict(inventory())
    ensure(refs.keys() == scope.tests.keys(), "test set")
    units = defaultdict(list)
    eligible = defaultdict(set)
    for c in scope.cases:
        eligible[c["node"]].update(c[k] for k in PRIMARY if c[k])
    uses = defaultdict(set)
    for n, keys in eligible.items():
        for t in keys:
            uses[t].add(n)
    for t, (code, *_) in refs.items():
        units[code].append(t)
    questions = []
    for t, (key, seq, one) in refs.items():
        questions.append(
            {
                "test": t,
                "family": key,
                "copies": len(units[key]),
                "first": units[key][0],
                "order": "".join(COLUMNS[j] for j in seq[:4]),
                "xz": seq.index(4) - 3,
                "xy": seq.index(5) - 3,
                "yz": seq.index(6) - 3,
                "singletons": joined(one),
                "primary": joined(uses[t]),
            }
        )
    focus = {r["node"]: r for r in rows(RESULTS / "disputed.tsv") if r["status"] == "crossing"}
    by_node = []
    for n, ts in eligible.items():
        groups = {refs[t][0] for t in ts}
        fixed = frozenset.intersection(*(refs[t][2] for t in ts)) if ts else frozenset()
        k = focus[n]
        q = sorted((int(panels[t, s, w]["usable"]), t, s, w) for t in ts for s in SIDES for w in "MN")
        by_node.append(
            {
                "node": n,
                "original": k["original_strict"],
                "vote": k["MN"],
                "strict": k["MN_strict"],
                "directed": len(ts),
                "families": len(groups),
                "mandatory": joined(fixed),
                "min_loci": q[0][0],
                "max_loci": q[-1][0],
                "min_test": q[0][1],
                "min_side": q[0][2],
                "min_window": q[0][3],
            }
        )
    ensure(len(by_node) == len(focus), "missing target")
    strict = [r for r in by_node if r["strict"] == "1"]
    primary = {q["test"] for q in questions if q["primary"]}
    champions = {t for r in strict for t in eligible[r["node"]]}

    def info(tests):
        return {
            "directed": len(tests),
            "families": len({refs[t][0] for t in tests}),
            "orientations": len({(refs[t][0], refs[t][1].index(4)) for t in tests}),
            "singleton": sum(bool(refs[t][2]) for t in tests),
        }

    summary = {
        "version": VERSION,
        "all": info(refs),
        "primary": info(primary),
        "retained": info(champions),
        "common_singleton": sum(bool(r["mandatory"]) for r in by_node),
        "retained_common_singleton": sum(bool(r["mandatory"]) for r in strict),
        "copies": dict(sorted(Counter(map(len, units.values())).items())),
        "expected_recomparisons": (len(refs) - len(units)) * len(SIDES) * 2 * len(meta["loci"]),
    }
    if trials:
        checks = proof(units, refs, Tapes(scope, trials, meta["trial_sha256"]))
        ensure(checks == summary["expected_recomparisons"], "skipped reordered cells")
    anchors = {r["left"]: r for r in rows(META / "pairs.tsv.gz")}
    required = [
        dict(node=r["node"], directed=r["directed"], families=r["families"], **anchors[v])
        for r in strict
        for v in r["mandatory"].split(",")
        if v
    ]
    summary["retained_tip_count"] = len({r["left"] for r in required})
    deliver(
        folder,
        dict(
            queries=questions,
            targets=by_node,
            **{"summary.json": dump(summary), "required.tsv": tsv(required)},
        ),
        verify,
    )
    return summary
