"""Separate each G54 layer and screening rule, then resolve every anchor intervention."""

import argparse
from collections import Counter
from pathlib import Path

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import LAYERS, Universe, check, read
from study.g40.constraints.storage import Tables, destination, digest
from study.g41.constraints.audit import FOCUS
from study.g49.independent.logic import YES

from .delta import Series
from .merge import POLICIES, convert

HERE = Path(__file__).resolve().parent
COLUMNS = "layer policy anchor requests conflicts deferred forced_in forced_out open newly_unique variables_sha256 new_sha256"
SPECIAL = {
    "",
    "tbuf8473715781a38cf67ec",
    "tbuc596ab43cf23829a536d",
    "tbu58aeca9b70144b22845b",
}


def evaluate(whole, before, changes, scope, anchors, prior, slow):
    series = Series(whole, before, changes, scope)
    f = series.family
    cache = {}
    feasible, invariant, known = 0, set(series.added.items()), set(series.added.items())
    summaries = []
    extra = []
    common = Counter()
    for a in anchors:
        delta = changes.get(a, ())
        key = frozenset(delta)
        check(len(delta) == len(key), "duplicate changed term")
        if key not in cache or a in SPECIAL:
            row, raw, added, edges = series.derive(key)
            if slow:
                check(f.solve(key) == (row, raw, added), "direct aggregation")
            if a in SPECIAL:
                f.explicit(key, raw, added)
                for x, y in sorted(edges):
                    common[a, *x, *y] += 1
            root = all(raw[i] != YES for i, b in series.index[FOCUS])
            cache[key] = row, root
            known.intersection_update(added.items())
            if not row[1] or scope == "whole" or series.zero[1]:
                invariant.intersection_update(added.items())
        row, root = cache[key]
        if a in SPECIAL:
            extra.append(
                (
                    a,
                    int(not row[1]),
                    row[1],
                    row[2],
                    int(root),
                    *(
                        added.get(k, "")
                        for k in ("i10-n00124", "i10-n00092", "i10-n36204")
                    ),
                )
            )
        summaries.append((a, *row))
        feasible += int(not row[1])
    return (
        summaries,
        extra,
        common,
        (
            len(anchors),
            len(cache),
            feasible,
            len(series.added),
            len(known),
            len(invariant),
            len(known & prior) if scope == "split" else "",
            sum(int(not cache[frozenset(changes.get(a, ()))][1]) for a in anchors),
        ),
    )


def run(study, out, slow):
    destination(out)
    files = Tables(HERE, out)
    u = Universe(study)
    anchors, before, changes = convert(u)
    rows, features, stats, pairs = [], [], [], []
    for layer in LAYERS:
        whole = baseline(u, layer)[0]
        prior = {
            (r["node"], r["original"])
            for r in read(study / "g49/results/identity.tsv.gz")
            if r["layer"] == layer and r["diagnostic_invariant"] == "1"
        }
        for scope in POLICIES:
            key = layer, scope
            result, events, examples, summary = evaluate(
                whole,
                before[layer],
                changes[key],
                scope,
                anchors,
                prior,
                slow,
            )
            rows.extend((*key, *r) for r in result)
            features.extend((*key, *r) for r in events)
            stats.append((*key, *summary))
            pairs.extend((*key, *r) for r in sorted(examples))
            print(stats[-1], flush=True)
            whole.cache.clear()
    files.table("solutions.tsv.gz", COLUMNS, rows)
    check(
        files.manifest[0][2] == digest(study / "g54/results/solutions.tsv.gz"),
        "main mismatch",
    )
    files.table(
        "summary.tsv",
        "layer policy cases requests hard_feasible base stable conditional G49_both root_impossible",
        stats,
    )
    files.table(
        "cases.tsv",
        "layer policy anchor hard_feasible conflicts deferred root_feasible group00124 group00092 group36204",
        features,
    )
    files.table(
        "case_pairs.tsv.gz",
        "layer policy anchor node block action other_node other_block other_action",
        pairs,
    )
    files.table("logic_manifest.tsv", "file rows sha256", files.manifest.copy())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, default=HERE.parents[1])
    p.add_argument("--out", type=Path)
    p.add_argument("--all-closures", action="store_true")
    a = p.parse_args()
    run(a.study, a.out, a.all_closures)
