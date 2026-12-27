"""Exhaustive omission tests and a tiny fully synthetic set of tapes."""

import gzip
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
import grade as g


def reject(call, reason):
    try:
        call()
    except ValueError as e:
        g.ensure(reason in str(e), ("unexpected failure", str(e)))
    else:
        raise ValueError("negative test not caught")


def naive(data):
    if len(data) < 2:
        return ("single" if data else "missing"), ()
    low = tuple(
        min(
            sum(Fraction(r[d], sum(r)) for j, r in enumerate(data) if j != drop) / (len(data) - 1)
            for drop in range(len(data))
        )
        for d in range(3)
    )
    return next((g.DIRECTIONS[i] for i, f in enumerate(low) if 2 * f > 1), "mixed"), low


def thresholds():
    k = 10**9
    values = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (1, 1, 0, 0),
        (3, 0, 1, 1),
        (1, 0, 0, 3),
    ]
    seen = 0
    for n in range(5):
        for data in product(values, repeat=n):
            full = g.combine(g.accumulate(Counter(data[::2])), g.accumulate(Counter(data[1::2])))
            g.ensure(g.resolve(full) == naive(data), ("omission", data))
            seen += 1
    near = [(k + 1, k, 0, 0), (k + 1, k + 2, 0, 0), (1, 0, 0, 0)]
    verdict, low = g.resolve(g.accumulate(Counter(near)))
    g.ensure(verdict == "xz" and float(low[0]) == 0.5 and 2 * low[0] > 1, "rounding")
    return seen


def unit(x, d, direction):
    counts = [0] * 4
    counts[direction] = x * d
    return x, 1, 1, d, *counts


def toy():
    tests = {"d": (2, 1, 1, 4), "a": (2, 1, 1, 2), "b": (2, 1, 1, 2), "c": (2, 1, 1, 1)}
    key = tuple(tests)
    kinds = {"M": (1, 1, 2, 1), "B": (0, 0, 1, 1), "K": (0, 0, 1, 0), "Z": (0, 0, 0, 1), ".": (0, 0, 0, 0)}
    letters = "MBKZ.MMBKZ"
    cells = {k: [] for k in ("pair", "left", "right")}
    for letter in letters:
        for size in tests.values():
            for side, x in zip(("pair", "pair", "left", "right"), kinds[letter], strict=True):
                direction = 0 if letter == "M" else 1
                cells[side].append(g.CELL.pack(*unit(x, size[-1], direction)))
    with TemporaryDirectory(dir=Path(__file__).resolve().parent) as temp:
        d = Path(temp)
        for side, raw in cells.items():
            (d / (side + ".bin.gz")).write_bytes(gzip.compress(b"".join(raw)))
        data, masks, _ = g.stream(d, tests, {key: (1, 1, 1, 1)}, n=len(letters))
        g.ensure(set(masks.values()) == {letters}, "mask")
        panels, _, _, votes = g.evaluate(data, masks)
        for r in panels:
            n = r["usable"]
            if r["window"] in "MS":
                g.ensure((n, r["vote"], r["n0"], r["n1"]) == (3, "xz", 2, 1), "matched halves")
            if r["window"] == "E":
                g.ensure(n == 4 and r["vote"] == "xy", "extra")
            if r["window"] == "N":
                g.ensure(n == 7 and r["vote"] == "mixed", "deletion tie")
        g.ensure(
            g.classify([key], votes) == {"M": "supports", "N": "mixed", "MN": "mixed"}, "classification"
        )
        shadow = {"d": (unit(1, 4, 0),) * 4, "a": (unit(1, 2, 0),) * 4, "b": (unit(1, 2, 0),) * 4}
        g.partition(shadow, ("d", "a", "b", ""), (0, 2, 2, 0))
        shadow["a"] = (unit(1, 2, 1),) * 4
        reject(lambda: g.partition(shadow, ("d", "a", "b", ""), (0, 2, 2, 0)), "partition")
        reject(lambda: g.stream(d, tests, {}, n=len(letters) - 1), "trailing")
        reject(lambda: g.stream(d, tests, {}, n=len(letters) + 1), "truncated")
    reject(
        lambda: g.square((unit(0, 1, 0), unit(0, 1, 0), unit(1, 1, 0), unit(1, 1, 0)), (1, 1, 1, 1)),
        "intersection",
    )
    reject(
        lambda: g.square((unit(1, 1, 0), unit(1, 1, 0), unit(2, 1, 1), unit(1, 1, 0)), (2, 1, 1, 1)),
        "disappears",
    )
    bad = unit(1, 1, 0)[:4] + (0, 0, 0, 0)
    reject(lambda: g.square((bad,) * 4, (1, 1, 1, 1)), "denominator")
    votes["c"]["N"] = ["yz", "xy"]
    g.ensure(g.classify([key], votes)["N"] == "mixed", "common control leaked")
    empty = ("", "", "", "")
    g.ensure(g.classify([empty], votes)["MN"] == "empty_D", "empty status")
    g.ensure(g.classify([], votes)["MN"] == "not_tested", "no case")
    votes["b"]["N"] = ["xz", "xy"]
    g.ensure(g.classify([key, empty], votes)["MN"] == "counter", "priority")


if __name__ == "__main__":
    print("Omission vectors", thresholds())
    toy()
    print("Synthetic windows, intersections and zero cases pass")
