"""G110. Exact, unbounded gain sets, top-down owner routing and canonical first splits."""

import sys
from collections import Counter
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from study.g62.independent import canonical as c
from study.g62.independent import pareto as p
from study.marine_inputs.inputs import load
from tibo.marine_joint_local import reload_domains
from tibo.systematics import ensure, rows, tsv

rates = ((3, 1), (3, 1), (5, 2))


def tip(obs):
    return tuple(
        (0, (0,), 0, (0,)) if z is None else (g, (1,), 0, (0,)) if z else (0, (0,), l, (0,))
        for z, (g, l) in zip(obs, rates, strict=True)
    )


def choose(x, y, g, l, external):
    scores = [x[i] + y[i] for i in (0, 2)]
    gains = [{a + b for a in x[i] for b in y[i]} for i in (1, 3)]
    result = []
    for parent in (0, 1):
        costs = [v + (l if parent else g) * int(parent != i) for i, v in enumerate(scores)]
        if external:
            allowed = [i for i, v in enumerate(costs) if v == min(costs)]
            result.extend(
                (
                    min(costs),
                    tuple(sorted({k + int(i > parent) for i in allowed for k in gains[i]})),
                )
            )
        else:
            result.extend((scores[parent], tuple(sorted(gains[parent]))))
    offset = min(result[0], result[2])
    return result[0] - offset, result[1], result[2] - offset, result[3]


@lru_cache(65536)
def join(a, b, external=True):
    return tuple(choose(x, y, g, l, external) for x, y, (g, l) in zip(a, b, rates, strict=True))


@contextmanager
def isolated():
    # Bound all caches whose keys omit the scoring rule to the patched interval.
    caches = (p.refinements, c.bad, c.keep, c.broken_path, c.unlinked)
    try:
        for f in caches:
            f.cache_clear()
        yield
    finally:
        for f in caches:
            f.cache_clear()


def audit(chen, folder, out):
    saved = list(rows(folder / "results.tsv"))
    profiles = list(rows(folder / "support.tsv"))
    groups = []
    states = [{} for _ in rates]
    for r in load(ROOT, chen):
        if not r["marine"]:
            continue
        for db, test in zip(
            states, (True, r["match"] != "same_name", r["material_direct"] == "1"), strict=True
        ):
            if test:
                db[r["g27"]] = int(r["marine"])
    obs = {u: tuple(db.get(u) for db in states) for u in states[0]}
    edge = {v: tip(v) for v in set(obs.values())}
    edge[None] = tip((None,) * 3)
    parent, a, b, _ = next(v for k, v in p.data() if k == ("g40", "strict", ""))
    base = dict(reload_domains())["d4"]
    target = next(
        r["block"]
        for r in rows(ROOT / "study/g69/witness/effects.tsv.gz")
        if r["node"] == "i10-n00092"
    )
    choices = {
        r["domain"]: frozenset(r["owners"].split(","))
        for r in rows(ROOT / "study/g92/results/domains.tsv")
    }
    with (
        isolated(),
        patch.object(p, "EDGE", edge),
        patch.object(p, "BLANK", edge[None]),
        patch.object(p, "attach", join),
        patch.object(c, "attach", join),
    ):
        for case, label in [("base", "d4-092"), ("outside", "d4-080"), ("both", "d4-080.092")]:
            opts = {k: frozenset(v) for k, v in {**base.options, target: choices[label]}.items()}
            result = c.result((parent, a, b, {0: opts}), obs)
            hist = Counter()
            for x, n in result.items():
                hist[tuple(y[3] for y in x)] += n
            by_mask = Counter()
            masks = set()
            for gains, n in sorted(hist.items()):
                mask = "".join(str(int(2 not in g)) for g in gains)
                by_mask[mask] += n
                masks.add(tuple(sum(1 << k for k in {min(3, v) for v in g}) for g in gains))
                groups.append(
                    {
                        "case": case,
                        "fail": mask,
                        "native": ",".join(map(str, gains[0])),
                        "no_same_name": ",".join(map(str, gains[1])),
                        "direct": ",".join(map(str, gains[2])),
                        "count": n,
                    }
                )
            ensure(
                masks
                == {
                    tuple(int(r[k]) for k in ("native", "no_same_name", "direct"))
                    for r in profiles
                    if r["case"] == case
                },
                "support mismatch",
            )
            sample = [r for r in saved if r["case"] == case]
            ensure(
                len(sample) == 8
                and all(
                    int(r["total"]) == sum(hist.values()) and int(r["count"]) == by_mask[r["fail"]]
                    for r in sample
                ),
                "census mismatch",
            )
            print(case, len(hist), "full optimal gain patterns verified", flush=True)
    if out:
        with out.open("x") as f:
            f.write(tsv(groups))
    else:
        ensure(tsv(groups) == (folder / "joint.tsv").read_text(), "joint")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chen", type=Path)
    parser.add_argument("--folder", type=Path, default=HERE / "results")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    audit(args.chen, args.folder, args.out)
