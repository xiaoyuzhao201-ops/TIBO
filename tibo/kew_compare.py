"""G33. Look up an original anchor, opposing edge, or four-region test."""

import argparse
from collections import Counter
from pathlib import Path

from .kew3 import META, bridge
from .kew_layers import edition
from .kew_prior import (
    HOME,
    INPUTS,
    RESULTS,
    VERSION,
    ZONES,
    expand,
    sha,
)
from .kew_votes import Tapes, collect, recount
from .systematics import dump, ensure, rows
from .window_counts import SIDES, WINDOWS


def reconcile(base=HOME / "independent"):
    """Re-expand every member hash from the independently enumerated projection sets."""
    union = set(bridge().values())
    known = {r["projection"]: sha(r["members"]) for r in rows(base / "projections.tsv.gz")}
    direct = {
        (k, r["node"]): r
        for k, t in (("A", "candidates"), ("B", "published"))
        for r in rows(INPUTS / (t + ".tsv.gz"))
    }
    counts = Counter((k, r["sha256"]) for (k, _), r in direct.items())
    for e in rows(base / "nodes.tsv.gz"):
        tag = e["tree"]

        def code(id_, tag=tag):
            return f"r3-n{int(id_):05}" if tag == "B" else id_

        r = direct.pop((tag, code(e["node"])))
        ensure(
            (code(e["parent"]), e["leaves"], e["visible"], known[e["projection"]])
            == (r["parent"], r["full"], r["projected"], r["sha256"])
            and int(e["copies"]) == counts[tag, r["sha256"]]
            and int(e["identical_other"]) == counts["B" if tag == "A" else "A", r["sha256"]],
            "incorrect projected group",
        )
        if tag == "A":
            status = {
                "cross": "crossing",
                "equal": "displayed",
                "all": "universe",
                "one": "singleton",
            }.get(e["state"], e["state"])
            ensure(
                (e["strict"], e["cross_projections"], e["cross_sources"], status)
                == (r["strict"], r["opponents"], r["source_opponents"], r["status"]),
                "projection status",
            )
    ensure(not direct, "omitted original branches")
    members = {}
    for t, r in zip(rows(INPUTS / "tests.tsv.gz"), rows(INPUTS / "matrix.tsv.gz"), strict=True):
        arms = expand(r, union)
        temp = {}
        encoded = []
        for zone, arm in arms.items():
            s = ",".join(map(str, sorted(arm)))
            encoded.append(s)
            temp[zone] = sha(s)
            ensure(
                len(arm) == int(t[zone]) and min(arm) == int(t["min_" + zone]), "wrong representative"
            )
        ensure(
            t["test"] == r["test"] and sha("|".join(encoded)) == t["sha256"],
            "wrong transcript question",
        )
        members[t["test"]] = temp
    issues = {(r["node"], r["B"]): r for r in rows(base / "issues.tsv.gz")}
    for c in rows(INPUTS / "cases.tsv.gz"):
        i = issues.pop((c["node"], c["b_sha256"]))
        ensure(
            c["a_sha256"] == i["A"]
            and i["A_top"] == c["a_ancestor"]
            and int(c["b_ancestor"][4:]) == int(i["B_top"])
            and int(c["published"].split(",")[0][4:]) == int(i["B_first"]),
            "nearest ancestor mismatch",
        )
        for z, col in zip(ZONES, ("D", "DA", "DB", "C"), strict=True):
            if c[z]:
                a = members[c[z]]
                ensure(
                    all(a[k] == i[k.upper()] for k in "xzy") and a["d"] == i[col], "different test arms"
                )
            else:
                ensure(i[col] == sha(""), "overlooked exterior")
    ensure(not issues, "missed independent case")


def details(test, profiles, cover, tapes=None, locus=None, all_members=False):
    row = next(r for r in rows(INPUTS / "matrix.tsv.gz") if r["test"] == test)
    pairs = {int(r["left"]): r for r in rows(META / "pairs.tsv.gz")}
    arms = expand(row, pairs.keys())
    item = {
        "test": test,
        "sizes": {k: len(v) for k, v in arms.items()},
        "fixed": {k: pairs[min(v)] for k, v in arms.items()},
        "views": {w: {s: profiles[test, s, w] for s in SIDES} for w in WINDOWS},
        "coverage": cover[test],
    }
    if all_members:
        item["members"] = {k: sorted(v) for k, v in arms.items()}
    if locus:
        ensure(
            tapes and locus in tapes.meta["loci"], "locus needs matching Kew transcripts and valid ID"
        )
        i = tapes.meta["loci"].index(locus)
        item["locus"] = {
            "gene": locus,
            "ordinal": i + 1,
            "pattern": cover[test]["pattern"][i],
            "fields": ["x", "z", "y", "d", "xz", "xy", "yz", "unresolved"],
            "cells": {w: {s: tapes.cells(test, s, w == "M")[i] for s in SIDES} for w in "MN"},
        }
    return item


def query(node=None, *, by=None, test=None, locus=None, trials=None, members=False):
    scope, panels, cover, info = collect()
    target = [r for r in rows(RESULTS / "decisions.tsv.gz") if node in (r["id"], r["node"])]
    if node:
        ensure(len(target) == 1, "node is not in the G31 N working layer")
    else:
        ensure(test, "provide a node or a four-region test")
    selected = [
        r
        for r in scope.cases
        if (not node or target[0]["node"] == r["node"])
        and (not by or by == r["b_sha256"] or by in r["published"].split(","))
        and (not test or test in (r[z] for z in ZONES))
    ]
    ensure(selected or not (by or test or locus or members), "opponent or query is absent")
    if test and not node:
        ids = {c["node"] for c in selected}
        target = [r for r in rows(RESULTS / "decisions.tsv.gz") if r["node"] in ids]
    answer = {"version": VERSION, "decisions": target, "cases": selected}
    if by or test or locus or members:
        keys = sorted({c[z] for c in selected for z in ZONES if c[z] and (not test or c[z] == test)})
        tapes = Tapes(scope, trials, info["trial_sha256"]) if trials else None
        answer["tests"] = [details(t, panels, cover, tapes, locus, members) for t in keys]
    return answer


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("node", nargs="?")
    p.add_argument("--branch", help="Kew 3.0 original r3-n ID or 64-digit projection SHA")
    p.add_argument("--test", help="g33-... test key")
    p.add_argument("--members", action="store_true")
    p.add_argument("--locus", help="Kew locus number, requires --trials")
    p.add_argument("--trials", type=Path)
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    if a.verify:
        ensure(
            not (a.node or a.test or a.locus or a.branch or a.members), "choose verification or lookup"
        )
        if a.trials:
            recount(a.trials)
        r = edition()
        reconcile()
        from .kew_reuse import reuse

        reuse(a.trials)
        print(VERSION, r["queries"], "queries, four hierarchies and independent projections verified")
        return
    if a.locus and not a.trials:
        p.error("--locus requires --trials")
    if a.node or a.test:
        print(
            dump(
                query(
                    a.node, by=a.branch, test=a.test, locus=a.locus, trials=a.trials, members=a.members
                )
            ),
            end="",
        )
    else:
        print((RESULTS / "summary.json").read_text(encoding="utf-8"), end="")


if __name__ == "__main__":
    main()
