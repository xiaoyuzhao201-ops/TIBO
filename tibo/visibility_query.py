"""G61. Retrieve a condition, its residual conflict paths, and changed membership bounds."""

import argparse
import gzip
from collections import defaultdict
from hashlib import sha256

from .benchmark import deliver
from .early_decisions import source
from .systematics import dump, ensure, rows
from .visibility import (
    G44,
    OUTPUT,
    PANELS,
    TARGETS,
    VERSION,
    WINDOWS,
    calculate,
    schedule,
)


def read(name):
    return rows(source(OUTPUT, name + (".tsv" if name in ("cases", "summary") else ".tsv.gz")))


def rowkey(r):
    return r["panel"], int(r["mask"]), r["window"]


def literal(r, prefix=""):
    return tuple(r[prefix + x] for x in ("node", "block", "action"))


def evidence(panel, window, mask, needed):
    """Only replace Z24 providers at the three local variables. Keep the other side of each conflict."""
    active = {v for j, v in enumerate(TARGETS) if mask >> j & 1}
    proof = defaultdict(list)
    path = G44 / "sources.tsv.gz"
    digest = next(r["sha256"] for r in rows(G44 / "manifest.tsv") if r["file"] == path.name)
    ensure(
        sha256(gzip.decompress(path.read_bytes())).hexdigest() == digest, "G44 provider mismatch"
    )
    for r in rows(path):
        if (r["panel"], r["scope"], r["layer"], r["status"]) != (
            panel,
            "split",
            "working",
            "direct",
        ):
            continue
        t = literal(r)
        if t in needed and t[:2] not in active:
            proof[t].append(
                dict(
                    panel=r["source_panel"],
                    record=r["record"],
                    question=r["question"],
                    vote=r["vote"],
                    window="native",
                )
            )
    for r in read("sources"):
        t = (r["node"], r["block"], "in" if r["question"] == "I" else "out")
        if (
            r["panel"] == panel
            and t[:2] in active
            and t in needed
            and r["window"] == window
            and int(r["flag"])
        ):
            proof[t].append(
                dict(
                    panel=r["source"],
                    record=r["record"],
                    question=r["question"],
                    vote=r["vote"],
                    window=window,
                )
            )
    ensure(proof.keys() == needed, "untraced endpoint")
    return {"/".join(k): proof[k] for k in sorted(proof)}


def query(
    panel="g40", mask=7, window="base_A", node="", block="", all_edges=False, all_groups=False
):
    ensure(
        panel in PANELS and (mask, window) in set(schedule()),
        "use mask 0 only with native, and 1..7 for a replacement",
    )
    tag = panel, mask, window

    def pick(key):
        return [r for r in read(key) if rowkey(r) == tag]

    (case,) = pick("cases")
    paths = pick("edges")
    live = [r for r in paths if r["change"] != "lost"]
    ensure(len(live) == int(case["conflicts"]), "different number of edges")
    matching = [
        r
        for r in live
        if any(
            (not node or n == node) and (not block or b == block)
            for n, b, s in (literal(r), literal(r, "other_"))
        )
    ]
    matching.sort(key=lambda r: r["outside"] != "1")
    show = matching if all_edges else matching[:1]
    needed = {literal(r, p) for r in show for p in ("", "other_")}
    result = dict(
        version=VERSION,
        layer="working",
        case=case,
        focus=pick("focus"),
        actions=pick("actions"),
        matching_conflicts=len(matching),
        displayed_conflicts=show,
        providers=evidence(panel, window, mask, needed) if needed else {},
        reference="G41 split_deferred, same treatment",
        hard_bounds_available=not live,
    )
    if node or block or all_groups:
        variables = [
            r
            for r in pick("variables")
            if (not node or r["node"] == node) and (not block or r["block"] == block)
        ]
        names = {r["node"] for r in variables}
        result["changed_variables"] = variables
        result["changed_groups"] = [r for r in pick("groups") if r["node"] in names]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel", choices=PANELS, default="g40")
    p.add_argument("--mask", type=int, choices=range(8), default=7)
    p.add_argument("--window", choices=WINDOWS)
    p.add_argument("--node", default="")
    p.add_argument("--block", default="")
    p.add_argument("--all-edges", action="store_true")
    p.add_argument("--all-groups", action="store_true")
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    if a.verify:
        deliver(OUTPUT, calculate(), True)
        print(dump(list(read("summary"))))
    else:
        try:
            print(
                dump(
                    query(
                        a.panel,
                        a.mask,
                        a.window or ("base_A" if a.mask else "native"),
                        a.node,
                        a.block,
                        a.all_edges,
                        a.all_groups,
                    )
                )
            )
        except ValueError as e:
            p.error(str(e))
