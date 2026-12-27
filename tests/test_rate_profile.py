"""Independent checks on the fixed Z24 topology and archived ecological labels."""
import cmath
import csv
from math import inf, log
import unittest

from tools import rate_profile as rp


class Profiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tips = rp.table("habitat/zuntini.tsv", "sample")
        cls.ages = rp.table("genetic/nuclear_ages.tsv.gz", "id")
        cls.links = {}
        for v, r in rp.table("genetic/nuclear.tsv.gz", "id").items():
            cls.links.setdefault(r["parent"], []).append(v)
        cls.models = {(s, m): model for s, m, model in rp.load(sensitivity=True)}
        with (rp.DATA / "ecology-extra/rates.tsv").open(encoding="utf8") as f:
            cls.rows = list(csv.DictReader(f, delimiter="\t"))

    def raw(self, scenario, scope, a, b):
        # Full tree, including unknown tips, no path compression or rescaling.
        # Each branch either retains its start or redraws from the equilibrium weights.
        def visit(v):
            if v in self.tips:
                row = self.tips[v]
                if scope == "mask_" + v or (scope == "direct" and row["material_direct"] == "0"):
                    return 1, 1
                return int(row["marine"] != "1"), int(row["marine"] != "0")
            u = w = 1
            for child in self.links[v]:
                x, y = visit(child)
                dt = float(self.ages[v][scenario]) - float(self.ages[child][scenario])
                retain = cmath.exp(-(a+b)*dt)
                redraw = (1-retain)*(b*x + a*y)/(a+b)
                u *= retain*x + redraw
                w *= retain*y + redraw
            return u, w
        return visit("z24-6c53cecea0213cdd")[0]

    def test_archived_profiles_and_directional_scores(self):
        best = {}
        self.assertEqual(len(self.rows), 4*27 + 26*3)
        for row in self.rows:
            key = row["clock"], row["scope"]
            a, b, ll, ratio = [float(row[k]) for k in ("gain", "loss", "log_likelihood", "loss_over_gain")]
            self.assertAlmostEqual(b/a, ratio, delta=max(1, ratio)*2e-10)
            self.assertAlmostEqual(self.models[key].likelihood(a, b), ll, delta=1e-8)
            if row["kind"] == "best":
                self.assertNotIn(key, best)
                best[key] = ll
            self.assertAlmostEqual(best[key] - ll, float(row["drop_from_best"]), delta=1e-8)
            if row["kind"] != "best" and ratio not in (0, 1):
                continue
            prob = self.raw(*key, a, b).real
            self.assertAlmostEqual(log(prob), ll, delta=1e-8)
            h = 1e-12
            # At fixed ratio the log-speed score should vanish, even for ratio zero.
            score = self.raw(*key, a*(1+1j*h), b*(1+1j*h)).imag / (h*prob)
            self.assertAlmostEqual(score, 0, delta=2e-6)
            if row["kind"] == "best":
                slope = self.raw(*key, a, b+1j*h*a).imag / (h*prob)
                if ratio == 0:
                    self.assertLess(slope, 0)
                else:
                    self.assertAlmostEqual(slope, 0, delta=2e-6)
        self.assertEqual(best.keys(), self.models.keys())
        for clock in ("age154", "age247"):
            boundary = {r["scope"] for r in self.rows if r["clock"] == clock
                        and r["kind"] == "best" and float(r["loss"]) == 0}
            self.assertEqual(boundary, {"direct", "mask_s31885"})

    def test_dense_search_and_symmetric_benchmark(self):
        reference = {("age154", "direct"): .0010848780334, ("age247", "direct"): .0007813671942,
                     ("age154", "all"): .0012572595831, ("age247", "all"): .0009195833110}
        for key, model in self.models.items():
            if key not in reference and key[1] != "mask_s31885":
                continue
            dense, rows = rp.scan(model, density=2)
            record, = [r for r in self.rows if (r["clock"], r["scope"]) == key and r["kind"] == "best"]
            self.assertAlmostEqual(dense.ll, float(record["log_likelihood"]), delta=1e-8)
            self.assertAlmostEqual(dense.ratio, float(record["loss_over_gain"]), delta=2e-5)
            if key in reference:
                sym, = [f for f in rows if f.ratio == 1]
                self.assertAlmostEqual(sym.gain / reference[key], 1, delta=2e-6)
            self.assertLess(rp.profile(model, 1e6).ll, dense.ll - 10)
            self.assertLessEqual(rp.profile(model, 1e-6).ll, dense.ll + 1e-9)

    def test_rate_limits(self):
        model = self.models["age154", "direct"]
        self.assertEqual(model.likelihood(0, .01), -inf)
        self.assertEqual(model.likelihood(0, 0), -inf)
        for ratio in (1, 4, 100):
            self.assertAlmostEqual(model.likelihood(1e5, ratio*1e5), model.saturated(ratio))
        for bad in (-1, inf, float("nan")):
            with self.assertRaises(ValueError):
                model.likelihood(bad, .01)
            with self.assertRaises(ValueError):
                rp.profile(model, bad)
