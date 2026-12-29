"""G82. Test marginal and joined votes on the same five leaves."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .legacy_five_counts import BASE, HOME, KEY
from .systematics import ensure, rows, tsv


def minimum(values):
    lows = []
    for h in (None, 0, 1):
        group = [v for i, v in values.items() if h is None or i % 2 == h]
        if len(group) < 2:
            return None
        lows.append((sum(group) - max(group)) / (len(group) - 1))
    return min(lows)


def evaluate(data):
    result = {
        "n": len(data),
        "n0": sum(i % 2 == 0 for i in data),
        "n1": sum(i % 2 for i in data),
    }
    den = {i: part.total() for i, part in data.items()}
    total = sum(data.values(), Counter())
    for arm, targets in (
        ("I", "ABC"),
        ("left", "ABC"),
        ("right", "ABC"),
        ("joint", ("BCC", "CCC")),
    ):
        result[arm] = ""
        for vote in targets:
            selected = [
                q
                for q in total
                if (
                    q == vote
                    if arm == "joint"
                    else q[("I", "left", "right").index(arm)] == vote
                )
            ]
            shares = {
                i: Fraction(sum(c[t] for t in selected), den[i])
                for i, c in data.items()
            }
            bound = minimum(shares)
            result[arm + "_" + vote] = str(bound) if bound is not None else ""
            if bound is not None and bound > Fraction(1, 2):
                ensure(not result[arm], "incompatible majority")
                result[arm] = vote
    return result


def assemble():
    cases = defaultdict(list)
    paired = {
        (tuple(r[c] for c in KEY), r["position"], r["R"]): r
        for r in rows(source(BASE / "results", "pairs.tsv.gz"))
    }
    for r in rows(source(HOME / "counts", "observed.tsv.gz")):
        k = tuple(r[c] for c in KEY)
        ref = paired.pop((k, r["position"], r["R"]))
        ensure(all(r[x] == v for x, v in ref.items()), "different inner leaf")
        parts = [
            {q: int(v) for q, v in (u.split("=") for u in s.split(","))}
            for s in r["counts"].split(";")
            if s != "-"
        ]
        ensure(
            parts
            and all(
                t[0] == r["Kew"] and t[3] == r["Z24"] for part in parts for t in part
            ),
            "inner not fixed",
        )
        cases[k].append((int(r["position"]), parts))
    ensure(not paired, "G70 coverage")
    profiles, frequencies, changes = [], [], []
    for k, observations in sorted(cases.items()):
        for source_id, start in (("K", 0), ("Z", 3)):
            base = dict(zip(KEY, k, strict=True), source=source_id)
            status = defaultdict(Counter)
            for window in ("closest", "farthest", "full"):
                grouped = defaultdict(Counter)
                sizes = {}
                for i, parts in observations:
                    use = (
                        parts
                        if window == "full"
                        else [parts[0] if window == "closest" else parts[-1]]
                    )
                    counts = Counter()
                    for part in use:
                        for t, v in part.items():
                            counts[t[start : start + 3]] += v
                    ensure(
                        sizes.setdefault(i, counts.total()) == counts.total(),
                        "outer size per pair",
                    )
                    grouped[i].update(counts)
                    if window == "full":
                        code = next(iter(counts))[0]
                        cc = counts[code + "CC"]
                        status[code][
                            "all" if cc == counts.total() else "mixed" if cc else "none"
                        ] += 1
                key = base | {"window": window}
                profile = evaluate(grouped)
                total = sum(grouped.values(), Counter())
                profiles.append(
                    key
                    | {
                        "quintets": total.total(),
                        "pairs": len(observations),
                        "BCC": total["BCC"],
                        "CCC": total["CCC"],
                    }
                    | profile
                )
                for triple, count in sorted(total.items()):
                    frequencies.append(key | {"triple": triple, "count": count})
            for code in "ABCU":
                c = status[code]
                changes.append(
                    base
                    | {
                        "I": code,
                        "pairs": c.total(),
                        "all_CC": c["all"],
                        "some_CC": c["mixed"],
                        "no_CC": c["none"],
                    }
                )
    return {
        "profiles.tsv": tsv(profiles),
        "changes.tsv": tsv(changes),
        "frequencies.tsv": tsv(frequencies),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or HOME / "results", assemble(), a.out is None))
