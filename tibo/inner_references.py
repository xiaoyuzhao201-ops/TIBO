"""G67. Right-side I sensitivity with all registered nonempty subsets."""

import argparse
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .inner_counts import HOME, targets
from .residual import edge, filter_graph, grade
from .residual_counts import PANELS, STUDY
from .systematics import ensure, rows, tsv

VERSION = "g20261228.67"
RULES = ("native", "testable", "required", "any_side", "subsets")


def origin():
    records = {
        r["unit"]: r["record"]
        for r in rows(source(STUDY / "g43/counts", "units.tsv.gz"))
    }
    for run, file, cols in (
        ("g43", "margins.tsv.gz", ("I_A", "I_B", "I_C", "I_U")),
        ("g64", "cells.tsv.gz", ("xz", "xy", "yz", "u")),
    ):
        scope = set(targets())
        for r in rows(source(STUDY / run / "counts", file)):
            if run == "g64" and (
                r["question"] != "I" or (r["node"], r["block"]) not in scope
            ):
                continue
            m = records[r["unit"]] if run == "g43" else r["record"]
            yield (
                (r["panel"], r["node"], m, int(r["position"])),
                tuple(int(r[x]) for x in cols),
            )


def quartet_data():
    data = defaultdict(lambda: defaultdict(dict))
    loci = {}
    for r in rows(source(HOME / "counts", "quartets.tsv.gz")):
        p, n, b, m = (r[x] for x in ("panel", "node", "block", "record"))
        i = int(r["position"])
        ensure(loci.setdefault(i, r["locus"]) == r["locus"], "ordinal error")
        column = data[p, n, b, m][r["R"]]
        ensure(
            i not in column and bool(r["vote"]) != bool(r["missing"]), "invalid quartet"
        )
        column[i] = r
    expected = dict(origin())
    for (p, n, b, m), cols in data.items():
        for i in loci:
            votes = [v[i]["vote"] for v in cols.values()]
            ensure(
                tuple(votes.count(x) for x in "ABCU") == expected.pop((p, n, m, i)),
                "wrong marginal",
            )
    ensure(not expected and len(loci) == 353, "missing observations")
    return data, loci


def vote(cols, right):
    seq = {}
    for i in next(iter(cols.values())):
        values = [cols[x][i]["vote"] for x in right if cols[x][i]["vote"]]
        if values:
            seq[i] = (len(values), *(values.count(x) for x in "ABC"))
    g = grade(seq)
    direction = (
        g["vote"]
        if g["vote"] == g["half0"] == g["half1"] and g["vote"] in ("B", "C")
        else ""
    )
    return g, direction


def assemble():
    out = defaultdict(list)
    data, loci = quartet_data()
    supported = defaultdict(set)
    for (p, n, b, m), cols in sorted(data.items()):
        key = {"panel": p, "node": n, "block": b, "record": m}
        right = sorted(cols)
        original = vote(cols, right)[1]
        failures = []
        tested = single = 0
        for count in range(1, len(right) + 1):
            for subset in combinations(right, count):
                g, direction = vote(cols, subset)
                missing = sorted(set(right) - set(subset))
                out["subsets"].append(
                    dict(
                        **key,
                        kept=",".join(subset),
                        dropped=",".join(missing),
                        **g,
                        direction=direction,
                    )
                )
                if len(missing) == 1:
                    tested += 1
                    if direction != original:
                        failures.extend(missing)
                if direction != original:
                    single += 1
        status = (
            "original_failed"
            if not original
            else "untestable"
            if not tested
            else "failed"
            if failures
            else "passed"
        )
        out["records"].append(
            dict(
                **key,
                direction=original,
                right=len(right),
                testable=tested,
                structural=len(right) + 2 - tested,
                status=status,
                failed=",".join(failures) if original else "",
                subset_failures=single if original else "",
            )
        )
        if original:
            for rule, accept in zip(
                RULES,
                (True, not failures, tested and not failures, False, not single),
                strict=True,
            ):
                if accept:
                    supported[p, rule, n, b].add(m)
        if p != PANELS[0]:
            prior = data[PANELS[0], n, b, m]
            for i, gene in loci.items():
                new = not any(v[i]["vote"] for v in prior.values())
                for r in right:
                    a, z = prior[r][i], cols[r][i]
                    if a["vote"] != z["vote"]:
                        ensure(z["vote"], "unexpected loss of coverage")
                        out["changes"].append(
                            dict(
                                **key,
                                position=i,
                                locus=gene,
                                R=r,
                                new_locus=int(new),
                                old_missing=a["missing"],
                                before=a["vote"],
                                after=z["vote"],
                            )
                        )
    graphs = defaultdict(set)
    for row in rows(STUDY / "g44/results/edges.tsv.gz"):
        if row["layer"] == "working" and row["scope"] == "split":
            graphs[row["panel"]].add(edge(row))
    for panel, edges in graphs.items():
        p = panel if panel in PANELS else PANELS[0]
        direct = {a[:2] for a, b in edges if a[:2] == b[:2]}
        active = {k for k in targets() if supported[p, "native", *k]}
        ensure(direct == active, "different original I endpoints")
        for rule in RULES:
            kept = {k for k in active if supported[p, rule, *k]}
            removed = {(*k, "in") for k in active - kept}
            left = filter_graph(edges, removed)
            for n, b in sorted(active):
                sources = ",".join(sorted(supported[p, rule, n, b]))
                out["decisions"].append(
                    {
                        "panel": panel,
                        "rule": rule,
                        "node": n,
                        "block": b,
                        "retained": int(bool(sources)),
                        "records": sources,
                    }
                )
            out["summary"].append(
                {
                    "panel": panel,
                    "rule": rule,
                    "original": len(edges),
                    "before": len(active),
                    "kept": len(kept),
                    "remaining": len(left),
                    "feasible": int(not left),
                }
            )
    return {name + ".tsv": tsv(lines) for name, lines in out.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    a = parser.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
