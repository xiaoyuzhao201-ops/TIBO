"""Z24 seagrass character, root fixed at 0. Standalone likelihood profiles, no tree fitting."""
import csv
import gzip
from dataclasses import dataclass
from functools import lru_cache
from math import exp, expm1, inf, isfinite, log, log1p
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[1] / "data"


def table(name, key):
    path = DATA / name
    opener = gzip.open if path.suffix == ".gz" else open
    result = {}
    with opener(path, "rt", encoding="utf8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if not row[key] or row[key] in result:
                raise ValueError(f"missing or duplicate {key} in {name}")
            result[row[key]] = row
    return result


def load(*, sensitivity=False):
    labels = table("habitat/zuntini.tsv", "sample")
    source = table("genetic/nuclear.tsv.gz", "id")
    ages = table("genetic/nuclear_ages.tsv.gz", "id")
    root = "z24-6c53cecea0213cdd"
    children = {v: [] for v in source}
    for v, r in source.items():
        if r["parent"]:
            children[r["parent"]].append(v)
    order = [root]
    for v in order:
        order.extend(children[v])
    tips = {v for v in order if not children[v]}
    if (len(order) != 355 or len(tips) != 178 or tips != labels.keys()
            or any(source[v]["sample"] != v for v in tips)):
        raise ValueError("Z24 subtree and ecological table mismatch")
    for scenario in ("age154", "age247"):
        age = {v: float(ages[v][scenario]) for v in order}
        if any(ages[v]["status"] != "exact" or not (isfinite(age[v]) and age[v] >= 0) for v in order):
            raise ValueError("invalid age mapping")
        times = {v: age[source[v]["parent"]] - age[v] for v in order[1:]}
        if min(times.values()) <= 0:
            raise ValueError("nonpositive duration")
        for scope in ("direct", "all"):
            data = {s: int(r["marine"]) for s, r in labels.items()
                    if r["marine"] and (scope == "all" or r["material_direct"] == "1")}
            if ((len(data), sum(data.values())) != ((59, 10) if scope == "direct" else (72, 12))
                    or set(data.values()) != {0, 1}):
                raise ValueError("unexpected coding")
            yield scenario, scope, Model(order, children, times, data)
            if sensitivity and scope == "all":
                if labels["s31885"]["scientific_name"] != "Ruppia maritima" or data["s31885"] != 0:
                    raise ValueError("Ruppia coding changed")
                for tip in sorted(s for s in data if labels[s]["material_direct"] == "0"):
                    reduced = {k: v for k, v in data.items() if k != tip}
                    yield scenario, "mask_" + tip, Model(order, children, times, reduced)


class Model:
    """Prune unobserved subtrees and compress one-child paths by the CTMC semigroup."""
    def __init__(self, order, children, times, data):
        if set(data.values()) != {0, 1} or not all(v in children and not children[v] for v in data):
            raise ValueError("expected both states on terminal observations")
        self.n, self.positive = len(data), sum(data.values())
        self.leaves = [(1 - v, v) for v in data.values()]
        self.ops = []
        keep = {v: (i, times[v]) for i, v in enumerate(data)}
        for v in reversed(order):
            kids = [keep[y] for y in children[v] if y in keep]
            if not kids:
                continue
            if len(kids) == 1 and v != order[0]:
                i, length = kids[0]
                keep[v] = i, length + times[v]
            else:
                keep[v] = self.n + len(self.ops), times.get(v, 0)
                self.ops.append(kids)
        lengths = [t for group in self.ops for _, t in group]
        self.low, self.high = log(1e-8 / max(lengths)), log(40 / min(lengths))

    def likelihood(self, gain, loss):
        if min(gain, loss) < 0 or not isfinite(gain + loss):
            raise ValueError("rates must be finite and nonnegative")
        if gain == 0:  # At least one observed positive, root fixed to 0.
            return -inf
        h = gain + loss
        p, q = gain / h, loss / h
        vals = self.leaves.copy()
        scale = 0.
        for group in self.ops:
            u = v = 1.
            for i, t in group:
                x, y = vals[i]
                decay, move = exp(-h*t), -expm1(-h*t)
                # Direct diagonal expressions retain small probabilities near the axes.
                u *= (q + p*decay)*x + p*move*y
                v *= q*move*x + (p + q*decay)*y
            norm = max(u, v)
            if norm == 0:
                return -inf
            scale += log(norm)
            vals.append((u / norm, v / norm))
        return scale + log(vals[-1][0]) if vals[-1][0] else -inf

    def saturated(self, ratio):
        # All terminal probabilities approach gain/(gain+loss).
        if not ratio:
            return -inf
        return (self.n - self.positive)*log(ratio) - self.n*log1p(ratio)


@dataclass(frozen=True, order=True)
class Fit:
    ll: float
    ratio: float
    gain: float
    loss: float


def golden(fn, a, b):
    c = (5**.5 - 1)/2
    u, v = b - c*(b-a), a + c*(b-a)
    left, right = fn(u), fn(v)
    for _ in range(36):
        if left.ll < right.ll:
            a, u, left = u, v, right
            v = a + c*(b-a)
            right = fn(v)
        else:
            b, v, right = v, u, left
            u = b - c*(b-a)
            left = fn(u)
    return max(left, right)


def peaks(fn, grid):
    values = [fn(x) for x in grid]
    candidates = [max(values)]
    for i in range(1, len(values)-1):
        a, b, c = [v.ll for v in values[i-1:i+2]]
        if b >= max(a, c) and b > min(a, c) + 1e-10:
            candidates.append(golden(fn, grid[i-1], grid[i+1]))
    return max(candidates)


def profile(model, ratio, steps=72):
    if not isfinite(ratio) or ratio < 0:
        raise ValueError("invalid loss/gain ratio")

    def evaluate(log_speed):
        gain = exp(log_speed)/(1+ratio)
        loss = gain*ratio
        return Fit(model.likelihood(gain, loss), ratio, gain, loss)

    grid = [model.low + (model.high-model.low)*i/steps for i in range(steps+1)]
    best = peaks(evaluate, grid)
    if best.ll <= model.saturated(ratio) + 1e-10:
        return Fit(model.saturated(ratio), ratio, inf, inf)
    if best in (evaluate(grid[0]), evaluate(grid[-1])):
        raise ValueError("expand speed grid")
    return best


def scan(model, density=1):
    @lru_cache(maxsize=None)
    def at(log2ratio):
        return profile(model, 2**log2ratio, 72*density)

    grid = [i/density for i in range(-12*density, 12*density+1)]
    boundary = profile(model, 0, 72*density)
    interior = peaks(at, grid)
    best = max(interior, boundary)
    if best == interior and best.ratio in (2**grid[0], 2**grid[-1]):
        raise ValueError("expand ratio grid")
    ceiling = model.saturated((model.n-model.positive)/model.positive)
    if best.ll <= ceiling + 1e-10:
        raise ValueError("no separation from infinite-speed limit")
    return best, [boundary] + [at(x) for x in grid]


def report(out):
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["clock", "scope", "kind", "loss_over_gain", "gain", "loss",
                     "log_likelihood", "drop_from_best"])
    for clock, scope, model in load(sensitivity=True):
        best, rows = scan(model)
        if scope.startswith("mask_"):
            rows = [fit for fit in rows if fit.ratio in (0, 1)]
        for kind, fit in [("best", best)] + [("profile", row) for row in rows]:
            writer.writerow([clock, scope, kind, *[format(x, ".11g") for x in (
                fit.ratio, fit.gain, fit.loss, fit.ll, best.ll-fit.ll)]])


if __name__ == "__main__":
    report(sys.stdout)
