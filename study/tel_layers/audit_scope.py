"""Check all recorded marker/layer slots against the G79 integer recurrence."""

import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from study.g79.independent.check import combine
from tibo.study_explain import Evidence
from tibo.study_scope import Scope, site


def audit():
    atlas = Scope()
    counts = Counter()
    for args, row in atlas.table("g76.counts.observed").items():
        k, position = args[:-1], args[-1]
        weighted = None
        leaves = n = num = 0
        for i, block in enumerate(row["counts"].split(";"), 1):
            step = str(i)
            layer = atlas.table("g76.counts.layers")[k[0], k[2], step]
            actual = site(Evidence(atlas), k, step, layer, position, "CC")
            if block == "-":
                label = "no_registration" if layer["size"] == "0" else "unobserved"
                assert actual["shell"]["value"] is None
            else:
                v = list(map(int, block.split(",")))
                weighted = combine(weighted, n, v)
                leaves += sum(v)
                num += v[10]
                n += 1
                label = "measured_positive" if v[10] else "measured_zero"
                assert actual["shell"]["value"] == v[10]
            assert actual["shell"]["code"] == label
            counts[label] += 1
            cumulative = actual["cumulative"]["value"]
            if n:
                assert cumulative["layers"] == n
                assert Fraction(cumulative["leaf"]) == Fraction(num, leaves)
                assert Fraction(cumulative["equal"]) == Fraction(weighted[10], sum(weighted))
            else:
                assert cumulative is None
    assert sum(counts.values()) == 135682
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit()
