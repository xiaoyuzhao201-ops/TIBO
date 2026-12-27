"""Independent continuous-time count audit via tilted matrix exponentials and Fourier inversion."""
import cmath
import csv
import gzip
import math
from pathlib import Path
from types import SimpleNamespace
import unittest

from tibo import clock_model as clock
from tibo.ancestry import posterior


DATA = Path(__file__).resolve().parents[1] / "data"
STEP = 1e-12
SIZE = 64


def nuclear():
    """Rebuild the crown subtree from raw sample paths, not a precomputed model."""
    with (DATA / "habitat/zuntini.tsv").open(encoding="utf-8") as f:
        tips = {r["sample"]: r for r in csv.DictReader(f, delimiter="\t")}
    with gzip.open(DATA / "genetic/nuclear.tsv.gz", "rt") as f:
        parent = {r["id"]: r["parent"] for r in csv.DictReader(f, delimiter="\t")}
    with gzip.open(DATA / "genetic/nuclear_ages.tsv.gz", "rt") as f:
        ages = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}

    def path(v):
        while v:
            yield v
            v = parent[v]

    common = set.intersection(*(set(path(t)) for t in tips))
    root = next(v for v in path(next(iter(tips))) if v in common)
    children = {root: []}
    for tip in tips:
        v = tip
        while v not in children:
            children[v] = []
            v = parent[v]
    for v in children:
        if v != root:
            children[parent[v]].append(v)
    return root, children, parent, ages, tips


def evidence(children, root, obs, times, rate, prior, selected=(), z=1, endpoint=False):
    """Joint PGF of observations and marked gains, without using posterior marginals."""
    def visit(x):
        u, v = int(obs.get(x) != 1), int(obs.get(x) != 0)
        for y in children.get(x, ()):
            a, b = visit(y)
            w = z if y in selected else 1
            mu = rate * times[y]
            # Exponential of mu * [[-1,w],[1,-1]]. Endpoint-only marking
            # instead places w on P01 after exponentiating the unmarked matrix.
            d = 1 if endpoint else cmath.sqrt(w)
            scale = cmath.exp(-mu)
            same = scale * cmath.cosh(mu * d)
            lower = scale * (cmath.sinh(mu * d) / d if d else mu)
            u *= same * a + w * lower * b
            v *= lower * a + same * b
        return u, v

    a, b = visit(root)
    return prior[0] * a + prior[1] * b


def independent_rate(likelihood):
    # A complex step avoids subtracting two nearly equal likelihoods.
    def slope(rate):
        return likelihood(rate + 1j * STEP).imag / STEP

    lo, hi = 1e-4, 3e-3
    if not slope(lo) > 0 > slope(hi):
        raise ValueError("reference maximum not bracketed")
    for _ in range(42):
        mid = (lo + hi) / 2
        if slope(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


class ClockAudit(unittest.TestCase):
    def test_published_masks(self):
        for prior in ([1, 0], [.5, .5]):
            with self.subTest(prior=prior):
                self.compare_published(prior)

    def compare_published(self, prior):
        root, children, parent, ages, tips = nuclear()
        self.assertEqual({v for v, kids in children.items() if not kids}, set(tips))
        self.assertEqual(len(tips), 178)
        for scenario in ("age154", "age247"):
            self.assertTrue(all(ages[v]["status"] == "exact" for v in children))
            times = {v: float(ages[parent[v]][scenario]) - float(ages[v][scenario])
                     for v in children if v != root}
            self.assertEqual(len(times), 354)
            self.assertGreater(min(times.values()), 0)
            for direct in (True, False):
                obs = {v: int(r["marine"]) for v, r in tips.items()
                       if r["marine"] and (not direct or r["material_direct"] == "1")}
                self.assertEqual((len(obs), sum(obs.values())), (59, 10) if direct else (72, 12))
                paths = set()
                for v in obs:
                    while v != root:
                        paths.add(v)
                        v = parent[v]
                self.assertEqual(len(paths), 152 if direct else 169)
                out = clock.analyze(children, root, obs, times, prior)
                self.assertEqual({v for v, e in out["edges"].items() if e["informed"]}, paths)

                def likelihood(rate):
                    return evidence(children, root, obs, times, rate, prior)

                estimate = independent_rate(likelihood)
                rate = out["fit"]["rate"]
                self.assertAlmostEqual(rate / estimate, 1, delta=2e-6)
                mass = likelihood(rate).real
                self.assertAlmostEqual(math.log(mass), out["fit"]["log_likelihood"], places=10)
                self.assertAlmostEqual(math.log(likelihood(estimate).real), math.log(mass), places=10)
                # A constant-state message on every missing subtree is exactly one.
                cropped = {x: [y for y in ys if y in paths] for x, ys in children.items()
                           if x in paths or x == root}
                for q in (estimate / 2, estimate, estimate * 2):
                    pruned = evidence(cropped, root, obs, times, q, prior)
                    self.assertAlmostEqual((pruned / likelihood(q)).real, 1, places=11)
                for key, selected in (("surveyed_paths", paths), ("full", set(times))):
                    with self.subTest(scenario=scenario, direct=direct, mask=key):
                        report = out[key]

                        def pgf(z, endpoint=False):
                            return evidence(children, root, obs, times, rate, prior,
                                            selected, z, endpoint) / mass

                        self.assertEqual(report["branch_count"], len(selected))
                        mean = pgf(1 + 1j * STEP).imag / STEP
                        end = pgf(1 + 1j * STEP, True).imag / STEP
                        self.assertAlmostEqual(mean, report["mean_gains"], places=10)
                        self.assertAlmostEqual(end, report["endpoint_gain"], places=10)
                        self.assertGreater(mean, end)
                        # Fourier aliasing is bounded by the Poisson total jump tail / P(data).
                        mu = rate * math.fsum(times.values())
                        self.assertLess(mu, SIZE)
                        self.assertLess(math.exp(-mu) * (math.e * mu / SIZE)**SIZE / mass, 1e-14)
                        points = [cmath.exp(2j * math.pi * j / SIZE) for j in range(SIZE)]
                        values = [pgf(z) for z in points]
                        probs = [math.fsum((v * z**(-k)).real for v, z in zip(values, points)) / SIZE
                                 for k in range(9)]
                        self.assertEqual(len(report["gains"]["probabilities"]), 9)
                        for p, target in zip(probs, report["gains"]["probabilities"]):
                            self.assertAlmostEqual(p, target, places=11)
                        self.assertAlmostEqual(1 - math.fsum(probs), report["gains"]["above_limit"],
                                               places=11)
                extra = out["full"]["duration"] - out["surveyed_paths"]["duration"]
                jumps = [out[k]["mean_gains"] + out[k]["mean_losses"]
                         for k in ("full", "surveyed_paths")]
                self.assertAlmostEqual(jumps[0] - jumps[1], rate * extra, places=10)

    def test_holdout_without_rate_leakage(self):
        root, children, parent, ages, tips = nuclear()
        times = {v: float(ages[parent[v]]["age154"]) - float(ages[v]["age154"])
                 for v in children if v != root}
        data = {v: int(r["marine"]) for v, r in tips.items()
                if r["marine"] and r["material_direct"] == "1"}
        for state in (0, 1):
            held = min(k for k in data if data[k] == state)
            training = {k: v for k, v in data.items() if k != held}
            fit = clock.analyze(children, root, training, times, [1, 0])
            rate = fit["fit"]["rate"]
            self.assertNotIn(held, fit["observed_tips"])
            self.assertFalse(fit["edges"][held]["informed"])
            p = [evidence(children, root, {**training, held: b}, times, rate, [1, 0]).real
                 for b in (0, 1)]
            self.assertAlmostEqual(math.log(sum(p)), fit["log_likelihood"], places=10)
            self.assertAlmostEqual(p[state] / sum(p), fit["nodes"][held][state], places=11)

    def test_synthetic_same_endpoint_and_hidden_edge(self):
        children = {"root": ["observed", "missing"]}
        times = {"observed": 1.0, "missing": 2.0}
        rate = .8
        post = posterior(children, "root", {"observed": 0}, [0, 1], [1, 0],
                         clock.kernels(times, rate))
        self.assertEqual(post["edges"]["observed"]["joint"][0][1], 0)
        for included in (set(), {"observed"}, {"missing"}, set(times)):
            result = clock.origin_distribution(children, "root", post, times, rate, included)
            a = 1 / math.cosh(rate) if "observed" in included else 1
            b = math.exp(-2 * rate) if "missing" in included else 1
            self.assertAlmostEqual(result["probabilities"][0], a * b)
            if included == {"observed"}:
                self.assertAlmostEqual(result["probabilities"][1], rate**2 * a / 2)
                self.assertGreater(result["probabilities"][1], 0)

    def test_star_likelihood(self):
        tips = [str(i) for i in range(1200)]
        score, _ = clock.objective({"r": tips}, "r", {s: int(s) % 2 for s in tips},
                                   dict.fromkeys(tips, 1.), [.5, .5])
        self.assertAlmostEqual(score(0), 600 * math.log((1 - math.exp(-4)) / 4), places=9)

    def test_invalid_time_and_prior(self):
        matrix = SimpleNamespace(children={"r": ["x"]})
        for dt in (0, -1, math.inf, -math.inf, math.nan):
            with self.assertRaises(ValueError):
                clock.kernels({"x": dt}, 1.)
        for tip in (1, 2, -1, math.inf, math.nan):
            ages = {s: dict(status="exact", age154=v) for s, v in (("r", 1), ("x", tip))}
            with self.assertRaises(ValueError):
                clock.chronogram(matrix, ages, "age154")
        with self.assertRaises(ValueError):
            clock.objective({"r": ["a", "b"]}, "r", {"a": 0, "b": 1},
                            {"a": 1, "b": 2}, [.5, .5000000001])
