"""Reweight the 16 joint counts directly, then check all G79 withdrawals."""

from collections import defaultdict
from fractions import Fraction
from math import gcd

from study.g76.independent.check import check, key, read


def combine(prev, n, curr):
    """Pool the mean of n shells with one more, cancelling common factors."""
    if not n:
        return curr
    a, b = sum(prev), sum(curr)
    new = [n * b * x + a * y for x, y in zip(prev, curr, strict=True)]
    d = gcd(*new)
    return [x // d for x in new]


def verify(data, row):
    cols = {"v_" + s: x for s, x in row.items()}
    return check(data, cols, "v", int(row.get("cumulative", 1)))


def main():
    assert __debug__

    def local(name):
        return read("../g79/results/" + name)

    exposures = defaultdict(dict)
    for r in read("counts/observed.tsv.gz"):
        exposures[key(r)][int(r["position"])] = [
            None if x == "-" else list(map(int, x.split(",")))
            for x in r["counts"].split(";")
        ]
    profile = {(key(r), int(r["step"])): r for r in local("profiles.tsv.gz")}
    legacy = {(key(r), int(r["step"])): r for r in read("results/profiles.tsv.gz")}
    windows = {(key(r), r["window"]): r for r in local("positions.tsv")}
    differences = {
        (key(r), r["window"], r["source"]): r for r in local("differences.tsv")
    }
    nbound, ndiff = 0, 0
    for r in local("summary.tsv"):
        k = key(r)
        seq = exposures.pop(k)
        totals = {}
        counts = defaultdict(int)
        history = []
        for j in range(int(r["steps"])):
            for i, values in seq.items():
                if values[j] is not None:
                    totals[i] = combine(totals.get(i), counts[i], values[j])
                    counts[i] += 1
            row = profile.pop((k, j + 1))
            prev = legacy.pop((k, j + 1))
            assert row["cumulative"] == prev["cumulative"]
            assert row["leaf_K"] == prev["near_K"] and row["leaf_Z"] == prev["near_Z"]
            nbound += verify(totals, row)
            history.append(row["K"] == row["Z"] == "C")
        assert r["full_K"] == row["K"] and r["full_Z"] == row["Z"]
        assert int(r["all_n"]) == len(seq) == len(totals)
        first = next((i + 1 for i, v in enumerate(history) if v), None)
        persistent = next(
            (i + 1 for i in range(len(history)) if all(history[i:])), None
        )
        assert r["first_C"] == str(first or "") and r["stable_C"] == str(
            persistent or ""
        )
        assert r["lost_after_C"] == (
            str(sum(not v for v in history[first:])) if first else ""
        )
        selected = {
            i: [v for v in x if v] for i, x in seq.items() if sum(map(bool, x)) >= 3
        }
        assert len(selected) == int(r["eligible"])
        for window, pos in (("closest", 0), ("second", 1), ("farthest", -1)):
            nbound += verify(
                {i: x[pos] for i, x in selected.items()}, windows.pop((k, window))
            )
            if not pos:
                continue
            for side, idx in (("K", slice(8, 12)), ("Z", slice(2, None, 4))):
                out = differences.pop((k, window, side))
                changes = {
                    i: Fraction(sum(x[pos][idx]), sum(x[pos]))
                    - Fraction(sum(x[0][idx]), sum(x[0]))
                    for i, x in selected.items()
                }
                assert len(changes) == int(out["n"])
                assert sum(x > 0 for x in changes.values()) == int(out["positive"])
                assert sum(x < 0 for x in changes.values()) == int(out["negative"])
                assert sum(x == 0 for x in changes.values()) == int(out["tied"])
                candidates = []
                for h in [-1, 0, 1]:
                    parts = [x for i, x in changes.items() if h < 0 or i % 2 == h]
                    total = sum(parts)
                    if h < 0:
                        assert total / len(parts) == Fraction(out["mean"]), (
                            k,
                            window,
                            side,
                            out,
                            total / len(parts),
                        )
                    candidates.extend((total - x) / (len(parts) - 1) for x in parts)
                assert min(candidates) == Fraction(out["minimum"])
                ndiff += 1
        nbound += verify({i: totals[i] for i in selected}, windows.pop((k, "equal")))
        nbound += verify(
            {i: list(map(sum, zip(*x, strict=True))) for i, x in selected.items()},
            windows.pop((k, "leaf")),
        )
    assert (
        not exposures and not windows and not differences and not profile and not legacy
    )
    print(nbound, "direction bounds and", ndiff, "difference profiles checked")


if __name__ == "__main__":
    main()
