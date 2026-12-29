"""G85. Compare joint thresholds without rewriting the original conflict graph."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_five import evaluate
from .native_five_counts import HOME, KEY, PANELS, STUDY, key, previous
from .residual import edge, filter_graph, grade
from .systematics import ensure, rows, tsv

WINDOWS = ("native", "loci", "paired")


def profiles():
    native = defaultdict(lambda: defaultdict(Counter))
    paired = defaultdict(lambda: defaultdict(Counter))
    old = defaultdict(dict)
    for (p, n, m, i), values in previous():
        old[p, n, m][i] = (sum(values), *values[:3])
    for r in rows(source(HOME / "counts", "observed.tsv.gz")):
        native[key(r)][int(r["position"])].update(
            {s[:3]: int(s[4:]) for s in r["counts"].split(",")}
        )
    for r in rows(source(STUDY / "g82/counts", "observed.tsv.gz")):
        cell = paired[key(r)][int(r["position"])]
        for group in r["counts"].split(";"):
            if group != "-":
                for raw in group.split(","):
                    cell[raw[3:6]] += int(raw[7:])
    ref = {
        key(r): r
        for r in rows(source(STUDY / "g82/results", "profiles.tsv"))
        if r["source"] == "Z" and r["window"] == "full"
    }
    for r in rows(source(STUDY / "g67/results", "records.tsv")):
        k = key(r)
        p, n, _b, m = k
        a = native.pop(k)
        c = paired.pop(k, {})
        o = grade(old[p, n, m])
        oc = (
            o["vote"]
            if o["vote"] == o["half0"] == o["half1"] and o["vote"] in ("A", "B", "C")
            else ""
        )
        original = r["direction"]
        for window, data in zip(WINDOWS, (a, {i: a[i] for i in c}, c), strict=True):
            ans = evaluate(data)
            if window == "native":
                ensure(ans["I"] == original, "original I mismatch")
            if window == "paired" and data:
                want = ref.pop(k)
                ensure(
                    all(str(v) == want[c] for c, v in ans.items()), "G82 discrepancy"
                )
            available = min(ans["n0"], ans["n1"]) >= 2
            if not available:
                ans = {k: v if k in ("n", "n0", "n1") else "" for k, v in ans.items()}
            hold = available and original in ("B", "C") and original == ans["I"]
            marginal = hold and ans["left"] == ans["right"] == "C"
            joint = hold and ans["joint"] == original + "CC"
            ensure(not joint or marginal, "joint without marginal")
            yield dict(
                zip(KEY, k, strict=True),
                window=window,
                original_I=original,
                original_O=oc,
                original_O_n=o["n"],
                available=int(available),
                quintets=sum(x.total() for x in data.values()),
                **ans,
                inner=int(hold) if available else "",
                marginal=int(marginal) if available else "",
                joined=int(joint) if available else "",
            )
    ensure(not native and not paired and not ref, "unvisited cases")


def assemble():
    items = list(profiles())
    support = defaultdict(list)
    for r in items:
        if r["original_I"] in ("B", "C") and r["original_O"] == "C":
            support[r["panel"], r["node"], r["block"], r["window"]].append(r)
    graphs = defaultdict(set)
    for r in rows(STUDY / "g44/results/edges.tsv.gz"):
        if r["layer"] == "working" and r["scope"] == "split":
            graphs[r["panel"]].add(edge(r))
    decisions, summary, remaining = [], [], []
    for panel, edges in sorted(graphs.items()):
        p = panel if panel in PANELS else PANELS[0]
        direct = sorted({a[:2] for a, b in edges if a[:2] == b[:2]})
        for window in WINDOWS:
            for test in ("inner", "marginal", "joined"):
                changed = set()
                unknown = 0
                for n, b in direct:
                    eligible = support[p, n, b, window]
                    yes = [r for r in eligible if r[test] == 1]
                    if yes:
                        state = "retained"
                    elif not eligible or any(not r["available"] for r in eligible):
                        state = "unavailable"
                        unknown += 1
                    else:
                        changed.add((n, b))
                        state = "not_retained"
                    decisions.append(
                        {
                            "panel": panel,
                            "node": n,
                            "block": b,
                            "window": window,
                            "test": test,
                            "state": state,
                            "original": ",".join(r["record"] for r in eligible),
                            "confirmed": ",".join(r["record"] for r in yes),
                        }
                    )
                for action in ("in", "out", "both"):
                    cut = {
                        (n, b, a)
                        for n, b in changed
                        for a in ("in", "out")
                        if action in (a, "both")
                    }
                    left = filter_graph(edges, cut)
                    result = {
                        "panel": panel,
                        "window": window,
                        "test": test,
                        "defer": action,
                    }
                    summary.append(
                        result
                        | {
                            "original": len(edges),
                            "direct": len(direct),
                            "unavailable": unknown,
                            "changed": len(changed),
                            "remaining": len(left),
                            "direct_left": sum(a[:2] == b[:2] for a, b in left),
                        }
                    )
                    for a, b in sorted(left):
                        remaining.append(
                            result
                            | dict(
                                zip(
                                    (
                                        "node",
                                        "block",
                                        "action",
                                        "other_node",
                                        "other_block",
                                        "other_action",
                                    ),
                                    a + b,
                                    strict=True,
                                )
                            )
                        )
    return {
        "profiles.tsv": tsv(items),
        "decisions.tsv": tsv(decisions),
        "summary.tsv": tsv(summary),
        "edges": remaining,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
