"""Recover every G63 per-locus integer and panel grade with a common integer divisor."""

import argparse
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from study.g63.independent.check import (
    COUNT,
    INNER,
    PROXY,
    RESULT,
    SISTER,
    V,
    check,
    index,
    table,
)


def grade(counts):
    n = len(counts)
    base = lcm(*(sum(v) for v in counts))
    expected = {}
    vote = "mixed" if n > 1 else "single" if n else "missing"
    for i, d in enumerate(V):
        values = [v[i] * (base // sum(v)) for v in counts]
        worst = min(sum(values) - x for x in values) if n > 1 else None
        expected["mean_" + d] = str(Fraction(sum(values), base * n)) if n else ""
        expected["min_" + d] = str(Fraction(worst, base * (n - 1))) if n > 1 else ""
        if d != "U" and n > 1 and 2 * worst > base * (n - 1):
            check(vote == "mixed", "competing exact majority")
            vote = d
    return vote, expected


def verify(counts, results):
    fixed = "policy view scope drop"
    meta = index(results, "grades", fixed + " tree")
    raw = index(results, "sites", fixed + " tree position")
    votes = index(results, "details", fixed + " tree part")
    combined = index(results, "paired", fixed + " part")
    seen = len(raw), len(meta), len(votes), len(combined)
    # Partition a locus into the original comparison, the novel code and
    # whether both were observed. Use only the raw non-aggregated tables.
    data = defaultdict(lambda: defaultdict(list))
    for t in ("joint", "own"):
        for r in table(counts, t):
            data[r["policy"], r["view"]][int(r["position"])].append(r)
    check(len(data) == 6, "missing observations")
    for (mode, view), positions in data.items():
        for lost in sorted({0, *INNER, *SISTER}) if view == "paired" else [0]:
            samples = defaultdict(dict)
            for n, observed in positions.items():
                by_code = defaultdict(list)
                for row in observed:
                    if lost in (int(row["a"]), int(row["c"])):
                        continue
                    by_code[int(row["a"]) == PROXY].append(row)
                original, proxy = by_code[False], by_code[True]
                if original:
                    samples["literal"][n] = original
                if lost:
                    continue
                if proxy:
                    samples["code_only"][n] = proxy
                samples["extended"][n] = original + proxy
                if proxy and original:
                    samples["both_literal"][n] = original
                    samples["both_code"][n] = proxy
                    samples["both_extended"][n] = original + proxy
                if proxy and not original:
                    samples["gained_code"][n] = proxy
            for scope, panels in samples.items():
                tag = mode, view, scope, str(lost)
                columns = [a + b for a in V for b in V] if view == "paired" else V
                events = {
                    j: Counter({col: sum(int(r[col]) for r in vals) for col in columns})
                    for j, vals in panels.items()
                }
                chosen = {
                    "all": list(events),
                    "even": [k for k in events if k % 2 == 0],
                    "odd": [k for k in events if k % 2],
                }
                if view == "paired":
                    for name, sites in chosen.items():
                        row = combined.pop((*tag, name))
                        summary = sum((events[n] for n in sites), Counter())
                        check(
                            all(int(row[c]) == summary[c] for c in columns)
                            and len(sites) == int(row["n"])
                            and sum(summary.values()) == int(row["quartets"]),
                            "wrong joint table",
                        )
                        off = [c for c in summary if c[0] != c[1]]
                        check(
                            sum(summary[c] for c in off) == int(row["different"])
                            and sum(summary[c] for c in off if "U" not in c)
                            == int(row["resolved_changes"]),
                            "mismatch totals",
                        )
                for i, reference in enumerate(("kew", "z24") if view == "paired" else (view,)):
                    totals = {}
                    for j, hist in events.items():
                        rec = raw.pop((*tag, reference, str(j)))
                        totals[j] = [
                            sum(n for pattern, n in hist.items() if pattern[i] == c) for c in V
                        ]
                        check(totals[j] == [int(rec[k]) for k in V], "marginal mismatch")
                    row = meta.pop((*tag, reference))
                    summary = []
                    for section, ids in chosen.items():
                        actual, values = grade([totals[j] for j in ids])
                        obs = votes.pop((*tag, reference, section))
                        check(
                            obs["vote"] == actual
                            and int(obs["n"]) == len(ids)
                            and all(obs[k] == v for k, v in values.items()),
                            "wrong exact votes",
                        )
                        check(
                            row["vote" if section == "all" else section] == actual
                            and int(row["n" if section == "all" else "n_" + section]) == len(ids),
                            "incorrect half",
                        )
                        summary.append(actual)
                    check(
                        row["unanimous"]
                        == (
                            summary[0]
                            if summary[0] in set("ABC") and len(set(summary)) == 1
                            else ""
                        )
                        and sum(sum(c) for c in totals.values()) == int(row["quartets"]),
                        "wrong direction",
                    )
    check(not (votes or raw or meta or combined), "unvisited output")
    print("Matched sites, summaries, exact means, transitions", seen)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=COUNT)
    p.add_argument("--results", type=Path, default=RESULT)
    a = p.parse_args()
    verify(a.counts, a.results)
