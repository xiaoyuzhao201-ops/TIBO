"""G70. Kew vs Z24 on exactly paired G67 quartets, retaining native controls."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_inner_counts import BASE, HOME
from .residual import grade
from .residual_counts import PANELS
from .systematics import ensure, rows, tsv


def profile(records):
    data = {}
    for i, seq in records.items():
        if seq:
            data[i] = (len(seq), *(seq.count(x) for x in "ABC"))
    result = grade(data)
    votes = [result[k] for k in ("vote", "half0", "half1")]
    result["direction"] = (
        votes[0] if len(set(votes)) == 1 and votes[0] in ("A", "B", "C") else ""
    )
    return result


def assemble():
    observed = defaultdict(dict)
    old = defaultdict(dict)
    for r in rows(source(BASE, "quartets.tsv.gz")):
        k = (r["panel"], r["node"], r["record"])
        key = (int(r["position"]), r["locus"], r["R"])
        observed[k][key] = r
    for r in rows(source(HOME / "counts", "quartets.tsv.gz")):
        k = (r["version"], r["node"], r["block"], r["record"])
        key = (int(r["position"]), r["locus"], r["R"])
        ensure(key not in old[k], "duplicate historical quartet")
        old[k][key] = r
    result = defaultdict(list)
    for (v, n, b, m), history in sorted(old.items()):
        for p in PANELS:
            current = observed[p, n, m]
            ensure(
                history.keys() == current.keys(),
                "partial registration, must separate windows",
            )
            key = {"version": v, "panel": p, "node": n, "block": b, "record": m}
            codes = Counter()
            for window in ("native", "paired"):
                previous, latest = defaultdict(list), defaultdict(list)
                for row, a in history.items():
                    z = current[row]
                    ensure(
                        all(a[x] == z[x] for x in ("L", "R", "e", "C", "block")),
                        "different quartet",
                    )
                    i, locus, right = row
                    x, y = a["vote"], z["vote"]
                    if window == "paired":
                        if not x or not y:
                            continue
                        codes[x + y] += 1
                        result["pairs"].append(
                            dict(**key, position=i, locus=locus, R=right, Kew=x, Z24=y)
                        )
                    if x:
                        previous[i].append(x)
                    if y:
                        latest[i].append(y)
                left, right = profile(previous), profile(latest)
                result["profiles"].append(
                    dict(
                        **key,
                        window=window,
                        **{"K_" + k: w for k, w in left.items()},
                        **{"Z_" + k: w for k, w in right.items()},
                    )
                )
                if window == "paired":
                    x, y = left["direction"], right["direction"]
                    state = (
                        ("same" if x == y else "different")
                        if x and y
                        else ("K_only" if x else "Z_only" if y else "neither")
                    )
                    result["summary"].append(
                        dict(
                            **key,
                            loci=left["n"],
                            quartets=sum(codes.values()),
                            changed=sum(c for (a, z), c in codes.items() if a != z),
                            resolved_change=sum(
                                c
                                for (a, z), c in codes.items()
                                if a != z and "U" not in (a, z)
                            ),
                            K=x,
                            Z=y,
                            state=state,
                        )
                    )
    return {
        "pairs": result.pop("pairs"),
        **{k + ".tsv": tsv(v) for k, v in result.items()},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
