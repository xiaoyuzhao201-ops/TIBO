"""G38 post hoc balance of a pooled mean. No extrapolation from absent measurements."""

import argparse
from fractions import Fraction
from pathlib import Path

from .benchmark import deliver
from .hydrolea_counts import ENDPOINTS
from .hydrolea_input import HOME
from .hydrolea_scores import collection, entries
from .systematics import ensure
from .window_counts import DIRECTIONS, decimal, exact

OUTPUT = HOME / "balance"


def balance(data, baseline):
    ensure(baseline in ENDPOINTS, "unknown baseline")
    other = next(e for e in ENDPOINTS if e != baseline)
    first, initial, _ = exact(entries(data, baseline, False))
    final, pooled, _ = exact(entries(data, "pool", False))
    together, a, _ = exact(entries(data, baseline, True))
    _, b, _ = exact(entries(data, other, True))
    extra = [r for r in data if not r[1][ENDPOINTS.index(baseline) + 1]]
    alone, extra_mean, _ = exact(entries(extra, other, False))
    n, m, c, h = first["usable"], final["usable"], together["usable"], alone["usable"]
    ensure(n + h == m and n >= c, "wrong membership of pooled comparison")
    result = {
        "baseline": baseline,
        "other": other,
        "n_base": n,
        "n_both": c,
        "n_added": h,
        "n_pool": m,
        "initial": first["vote"],
        "pooled": final["vote"],
    }
    for k in DIRECTIONS:
        if n:
            change = pooled[k] - initial[k]
            substitute = Fraction(c, 2 * m) * (b[k] - a[k]) if c else Fraction(0)
            added = Fraction(h, m) * (extra_mean[k] - initial[k]) if h else Fraction(0)
            ensure(change == substitute + added, "replacement and visibility do not sum exactly")
        result["base_" + k] = first[k]
        result["pool_" + k] = final[k]
        result["other_only_" + k] = alone[k]
        result["total_" + k] = decimal(change) if n else ""
        result["substitution_" + k] = decimal(substitute) if n else ""
        result["addition_" + k] = decimal(added) if n else ""
    return result


def run(folder=OUTPUT, verify=True):
    records = []
    for (scope, v, test), data in collection().items():
        for endpoint in ENDPOINTS:
            records.append(dict(scope=scope, version=v, test=test, **balance(data, endpoint)))
    return deliver(folder, {"means": records}, verify)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(run(a.out or OUTPUT, a.out is None))
