"""Exhaustively exercise the production bit-mask solver on small synthetic cut systems."""

import sys
from itertools import combinations
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import check, solve


def verify(n, lo, hi, cuts):
    witnesses = []
    for s in range(1 << n):
        if lo & ~s or s & ~hi:
            continue
        if all(not s & ~cap or not hit & ~s for hit, cap in cuts):
            witnesses.append(s)
    count, left, right, shown, _ = solve(lo, hi, cuts)
    check(count == len(witnesses), ("ways", n, lo, hi, cuts))
    if witnesses:
        check(left == min(witnesses) and right == max(witnesses), "extrema")
    else:
        check(left is None and right is None, "infeasible")
    check(shown == sum(a == b and a in witnesses for a, b in cuts), "shown")


def main():
    rng = Random(271)
    tests = 0
    for n in range(1, 8):
        pairs = [(a, b) for a in range(1 << n) for b in range(1 << n) if not a & ~b]
        masks = [(b, a) for a, b in pairs]
        if n <= 4:
            for length in range(3):
                for cuts in combinations(masks, length):
                    for lo, hi in pairs:
                        verify(n, lo, hi, cuts)
                        tests += 1
        else:
            for _ in range(2500):
                lo, hi = rng.choice(pairs)
                verify(n, lo, hi, rng.sample(masks, rng.randint(1, 7)))
                tests += 1
    print(tests, "synthetic cut systems verified")


if __name__ == "__main__":
    main()
