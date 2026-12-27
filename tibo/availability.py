"""G31. Query G27 branch tests at matched, expanded and source-specific coverage."""

import argparse
import json
from pathlib import Path

from .systematics import check_file, dump, ensure, rows
from .window_counts import (
    G27,
    RESULTS,
    SIDES,
    VERSION,
    ZONES,
    Scope,
    Tapes,
    observed,
    side_profiles,
)
from .windows import COUNTS, PATTERN, edition, recount


def raw_query(scope, key, paired, own, meta, locus=None):
    ensure(check_file(own / "trials.json") == meta["native"], "unexpected native counts")
    t = Tapes(scope, paired, own)
    data, classes = observed(t, scope, key)
    mask = [c == "shared" for c in classes]

    def stringify(d):
        return {w: {k: str(v) for k, v in values.items()} for w, values in d.items()}

    details = {}
    for s in SIDES:
        profiles, _, means, mins = side_profiles(data[s], mask)
        details[s] = {
            "votes": {k: r["vote"] for k, r in profiles.items()},
            "means": stringify(means),
            "minima": stringify(mins),
        }
    details["order"] = ["X", "Z", "Y", "D", "XZ", "XY", "YZ", "unresolved"]
    details["cells"] = [
        {
            "locus": name,
            "visibility": classes[j],
            **{side: {"M": data[side][True][j], "N": data[side][False][j]} for side in SIDES},
        }
        for j, name in enumerate(t.order)
        if locus is None or name == str(locus)
    ]
    return details


def query(node, *, branch=None, policy=None, test=None, locus=None, paired=None, own=None):
    results = next(
        (r for r in rows(RESULTS / "decisions.tsv.gz") if node in (r["node"], r["id"])), None
    )
    ensure(results, "unknown G10 candidate")
    target = results["node"]
    contexts = [
        r
        for r in rows(RESULTS / "contexts.tsv.gz")
        if r["node"] == target
        and (not branch or branch == r["branch"])
        and (not policy or policy == r["policy"])
        and (not test or test in {r[f] for f in ZONES})
    ]
    if branch or policy or test:
        ensure(contexts, "no registered test for these criteria")
    profile = {"version": VERSION, "candidate": results, "contexts": contexts}
    if not contexts:
        ensure(not (locus or paired or own), "untested candidate")
        return profile
    selected = {test} if test else {c[f] for c in contexts for f in ZONES}
    info = {
        r["test"]: {"regions": r, "panels": [], "effects": []}
        for r in rows(G27 / "inputs/comparisons.tsv.gz")
        if r["test"] in selected
    }
    profile["limitations"] = [
        r for r in rows(RESULTS / "blockers.tsv") if r["node"] == target and r["test"] in selected
    ]
    meta = json.loads((COUNTS / "index.json").read_text())
    if locus is not None:
        ensure(str(locus) in meta["order"], "unknown locus")
    for r in rows(COUNTS / "coverage.tsv.gz"):
        if r["test"] in selected:
            pattern = r.pop("pattern")
            info[r["test"]]["visibility"] = r
            if locus is not None:
                info[r["test"]]["locus"] = {
                    str(locus): PATTERN[pattern[meta["order"].index(str(locus))]]
                }
            elif test:
                info[r["test"]]["loci"] = {
                    label: [k for k, g in zip(meta["order"], pattern, strict=True) if g == b]
                    for b, label in PATTERN.items()
                }
    for name in ("panels", "effects"):
        for r in rows(COUNTS / (name + ".tsv.gz")):
            if r["test"] in selected:
                info[r["test"]][name].append(r)
    profile["tests"] = info
    if paired or own:
        ensure(paired and own and test, "provide --paired and --own plus one --test")
        profile["exact"] = raw_query(Scope(), test, paired, own, meta, locus)
    return profile


def main():
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group(required=True)
    m.add_argument("node", nargs="?")
    m.add_argument("--verify", action="store_true")
    m.add_argument("--summary", action="store_true")
    m.add_argument("--build", type=Path, metavar="NEW_DIRECTORY")
    p.add_argument("--branch")
    p.add_argument("--policy", choices=("same_unit", "literal_runs"))
    p.add_argument("--test", help="one G27 final-stage test ID")
    p.add_argument("--locus", type=int, help="one Kew/Z24 locus number")
    p.add_argument("--paired", type=Path, help="TIBO-G27-quartets/g25")
    p.add_argument("--own", type=Path, help="TIBO-G31-windows")
    p.add_argument("--review", type=Path, help="new dump from study/g31/independent/recheck.py")
    a = p.parse_args()
    if bool(a.paired) != bool(a.own):
        p.error("--paired and --own are used together")
    if not a.node and any(k is not None for k in (a.test, a.branch, a.policy, a.locus)):
        p.error("a specific query requires a candidate")
    if (a.summary and a.own) or a.review and not (a.own and (a.verify or a.build)):
        p.error("use --verify or --build and both count directories for the review")
    if a.summary:
        print((RESULTS / "summary.json").read_text(), end="")
    elif a.node:
        try:
            result = query(
                a.node,
                branch=a.branch,
                policy=a.policy,
                test=a.test,
                locus=a.locus,
                paired=a.paired,
                own=a.own,
            )
        except ValueError as err:
            p.error(str(err))
        print(dump(result), end="")
    else:
        if a.build and (a.build.exists() or not a.own):
            p.error("--build needs a new directory, --paired and --own")
        if a.own:
            recount(a.paired, a.own, a.review, a.build / "counts" if a.build else COUNTS, a.verify)
            print("Matched and individual per-locus votes replayed")
        edition(
            a.build / "results" if a.build else RESULTS,
            a.verify,
            a.build / "counts" if a.build else COUNTS,
        )
        print(VERSION, "coverage, thresholds, decisions and eight tree views checked")
        if not a.own:
            print("Used public summaries. Supply both archives for per-locus replay.")


if __name__ == "__main__":
    main()
