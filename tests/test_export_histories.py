"""Cross-check portal histories against TEL, public spectra and integer counts."""

import csv
import gzip
import json
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from unittest.mock import patch

from tools import export_histories as portal


def rows(path):
    with (gzip.open if path.endswith(".gz") else open)("study/" + path, "rt", encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


class PortalHistories(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        data = portal.export()
        # Object keys and numeric values must survive actual JSON serialization.
        text = json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":"))
        cls.payload = json.loads(text)
        cls.views = cls.payload["g29"]["views"]
        cls.sap = cls.payload["g30"]
        cls.questions = {c["id"]: c for c in cls.sap["cases"]} | cls.sap["controls"]
        cls.packed = gzip.compress(text.encode(), compresslevel=7, mtime=0)

    def test_snapshot(self):
        self.assertLess(len(self.packed), 120_000)
        for code in ("29", "30"):
            body = self.payload["g" + code]
            self.assertEqual(body["version"], "g20261227." + code)
            for key, path in body["sources"].items():
                if key != "tables":
                    self.assertTrue(Path(path).is_file())
        with patch.dict(portal.INVENTORIES, {"g29/results": "0" * 64}):
            with self.assertRaisesRegex(ValueError, "inventory"):
                portal.export()

    def test_every_fixed_case_against_tel(self):
        with gzip.open("study/tel16/public.tel.json.gz", "rt", encoding="utf-8") as f:
            doc = json.load(f)
        self.assertEqual(len(self.views), 39)
        self.assertEqual(len({v["topology"] for v in self.views.values()}), 26)
        pending = {
            (name, field, scope, root, cost)
            for name, v in self.views.items()
            for field, scopes in v["profiles"].items()
            for scope, p in scopes.items()
            for root, costs in p["exact"].items()
            for cost in costs
        }
        self.assertEqual(len(pending), 5148)
        missing = 0
        for kind, n in (("historyProfiles", 4212), ("formProfiles", 936)):
            self.assertEqual(len(doc[kind]), n)
            for r in doc[kind]:
                name, field, scope, root = (r[k] for k in ("view", "traitCode", "coverage", "root"))
                v = self.views[name]
                for k, value in r["sampling"].items():
                    self.assertEqual(v["outside_count" if k == "outside" else k], value)
                obs = v["profiles"][field][scope]
                self.assertEqual(obs["evidence"], r["observations"])
                self.assertEqual(obs["observed"] + obs["unknown"], v["units"])
                self.assertEqual(obs["observed"], r["observed"])
                counts = r["stateCounts"]
                self.assertEqual(obs["counts"], [counts[str(i)] for i in range(len(counts))])
                if "cost" in r:
                    cost = r["cost"]
                    columns = ("root", "fromLand", "fromEmergent", "fromSubmerged", "exits")
                else:
                    cost = f"{r['costGain']}:{r['costLoss']}"
                    columns = ("root", "gains", "losses")
                pending.remove((name, field, scope, root, cost))
                result = obs["exact"][root][cost]
                self.assertEqual(result["score"], r["score"])
                self.assertEqual(result["optima"], [[int(o[k]) for k in columns] for o in r["optima"]])
                if not obs["observed"]:
                    self.assertEqual(
                        (name, obs["evidence"], result["score"]), ("onekp", "no_observations", 0)
                    )
                    missing += 1
        self.assertFalse(pending)
        self.assertEqual(missing, 132)

    def test_rate_endpoints_and_conditioning(self):
        for v in self.views.values():
            for field, scopes in v["profiles"].items():
                for p in scopes.values():
                    if field == "author_form":
                        self.assertNotIn("regimes", p)
                        continue
                    for root, options in p["exact"].items():
                        for cost, result in options.items():
                            rate = Fraction(*map(int, cost.split(":")))
                            found = {
                                (s, x, y) for s, x, y, lo, hi in p["regimes"][root]
                                if Fraction(lo) <= rate and (hi == "inf" or rate <= Fraction(hi))
                            }
                            self.assertEqual(found, set(map(tuple, result["optima"])))
        v = self.views["g27_working"]
        form = v["profiles"]["author_form"]["all"]["exact"]["free"]["equal"]
        self.assertEqual(len(form["optima"]), 9)
        self.assertIn([0, 1, 12, "9", "inf"], v["profiles"]["marine"]["all"]["regimes"]["0"])
        linked = self.views["g27_working_linked"]
        self.assertEqual((v["topology"], v["units"]), (linked["topology"], linked["units"]))
        self.assertEqual((v["coding"], linked["coding"]), (301, 506))
        self.assertEqual(self.views["g28_strict"]["outside_count"], 21643)

    def test_all_refinements_paths_and_masking(self):
        count = Counter()
        for v in self.views.values():
            p = v["profiles"]["marine"]["all"]
            for treatment, roots in v["sensitivity"].items():
                for root, r in roots.items():
                    count["cases"] += 1
                    if treatment == "native":
                        self.assertEqual(
                            p["exact"][root]["1:1"], dict(score=r["hard"], optima=r["hard_optima"])
                        )
                    spec = r["spectra"]
                    self.assertEqual(min(map(int, spec)), r["joint"])
                    self.assertEqual(max(map(int, spec)), r["worst"])
                    self.assertEqual(set(spec[str(r["joint"])]), {o[1] for o in r["joint_optima"]})
                    count["scores"] += len(spec)
                    count["directions"] += sum(map(len, spec.values()))
                for path in v["paths"].get(treatment, {}).values():
                    count["paths"] += 1
                    count["edges"] += len(path["edges"])
                    self.assertEqual(path["length"], len(path["edges"]))
                    for j, (_, _, pairs) in enumerate(path["edges"], 1):
                        possible = set()
                        for changes in path["changes"]:
                            old = sum(step < j for step in changes) % 2
                            possible.add(f"{old}{old ^ int(j in changes)}")
                        self.assertEqual(possible, set(pairs))
            for model, stats in v["masking"].items():
                self.assertEqual(stats["tests"], p["observed"])
                self.assertEqual(len(stats["changes"]), stats["tests"] - stats["unchanged"])
                count[model] += stats["tests"]
        self.assertEqual(
            count,
            dict(cases=351, scores=2079, directions=24306, paths=291, edges=1917, hard=4611, joint=4611),
        )
        path = self.views["g27_working"]["paths"]["native"]["tbm014958"]
        self.assertEqual(path["changes"], [[], [6, 8]])

    def test_projection_and_shared_material(self):
        dimensions = len(self.sap["plan"]), len(self.questions), len(self.sap["tips"])
        self.assertEqual(dimensions, (40, 14, 112))
        excluded = {r["id"] for r in rows("g30/results/plan.tsv") if r["eligible"] == "0"}
        self.assertFalse(excluded.intersection(self.questions))
        for r in self.sap["plan"]:
            self.assertIn(r["zone"], ("C", "DA", "DB", "D", "fixed"))
            self.assertEqual(r["primary"], (r["policy"], r["zone"]) == ("same_unit", "C"))
            arms = self.questions[r["id"]]["arms"]
            union = set()
            for z, tips in arms.items():
                self.assertEqual(r[z], len(tips))
                self.assertFalse(union.intersection(tips))
                union.update(tips)
            self.assertTrue(set(map(str, union)) <= self.sap["tips"].keys())
        self.assertEqual(self.sap["tips"]["10990"]["record"], "tbm025902")
        self.assertEqual(len(self.sap["cases"]), 4)
        self.assertEqual({tuple(c["arms"]["z"]) for c in self.sap["cases"]}, {(10990,)})
        for node, layers in self.sap["impact"].items():
            votes = [
                c["weights"]["raw"]["row"]["direction"]
                for c in self.sap["cases"] if c["node"] == node
            ]
            self.assertEqual(len(votes), layers["working"]["tests"])
            self.assertEqual(layers["working"]["retained"], not set(votes).intersection({"xy", "yz"}))
            self.assertEqual(layers["strict"]["retained"], set(votes) == {"xz"})

    def check_fractions(self, target, cells):
        usable = [x for x in cells if sum(x)]
        n = len(usable)
        self.assertEqual(n, target["usable"])
        self.assertEqual(len(cells) - n, target["missing"])
        self.assertEqual(sum(map(sum, cells)), target["instances"])
        self.assertEqual(target["direction"], "xz")
        for i, outcome in enumerate(("xz", "xy", "yz", "unresolved")):
            values = [Fraction(x[i], sum(x)) for x in usable]
            self.assertEqual(Fraction(target[outcome]), sum(values) / n)
            self.assertEqual(Fraction(target[outcome + "_low"]), (sum(values) - max(values)) / (n - 1))

    def test_individual_quartets_and_raw_rows(self):
        shared = set()
        robust = []
        for c in self.sap["cases"]:
            self.assertEqual([r[0] for r in c["raw_rows"]], list(range(1, 344)))
            self.assertTrue(all(prod(r[1:5]) == sum(r[5:]) for r in c["raw_rows"]))
            shared.add(tuple(r[0] for r in c["raw_rows"] if sum(r[5:])))
            expected = set(product(*(c["arms"][k] for k in "xzyd")))
            self.assertEqual({tuple(r[:4]) for r in c["quartets"]}, expected)
            row = [r[5:] for r in c["raw_rows"]]
            quartet = [r[4:] for r in c["quartets"]]
            self.assertEqual(list(map(sum, zip(*row))), list(map(sum, zip(*quartet))))
            self.check_fractions(c["weights"]["raw"]["row"], row)
            self.check_fractions(c["weights"]["raw"]["quartet"], quartet)
            robust.append(sum(sum(v) > 1 and 2 * (v[0] - 1) > sum(v) - 1 for v in quartet))
        self.assertEqual((len(shared), len(shared.pop())), (1, 25))
        self.assertEqual(robust, [225, 400, 250, 1575])
        self.assertIn([10960, 10990, 10945, 11045, 12, 2, 1, 8], self.sap["cases"][0]["quartets"])

    def test_all_material_withdrawals(self):
        pending = {(r["id"], int(r["tip"])): r for r in rows("g30/results/withdrawals.tsv")}
        unavailable = Counter()
        for c in self.sap["cases"]:
            for r in c["withdrawals"]:
                tip = r["tip"]
                actual = pending.pop((c["id"], tip))
                self.assertIn(tip, c["arms"][r["side"]])
                for key, value in r.items():
                    self.assertEqual("" if value is None else str(value), actual[key])
                if not r["usable"]:
                    self.assertEqual(len(c["arms"][r["side"]]), 1)
                    self.assertEqual(r["direction"], "missing")
                    self.assertIsNone(r["xz"])
                    self.assertIsNone(r["xz_low"])
                    unavailable[tip] += 1
                else:
                    self.assertEqual(r["direction"], "xz")
                    self.assertGreater(Fraction(r["xz_low"]), Fraction(1, 2))
        self.assertFalse(pending)
        self.assertEqual(unavailable, {10990: 4, 11045: 2})

    def test_coverage_and_controls(self):
        weights = {
            (key, source, mode): stats
            for key, q in self.questions.items()
            for source, modes in q["weights"].items()
            for mode, stats in modes.items()
        }
        self.assertEqual(len(weights), 224)
        for r in rows("g30/results/weights.tsv.gz"):
            if r["id"] in self.questions:
                w = weights.pop((r["id"], r["source"], r["weight"]))
                self.assertEqual(w["possible"], w["usable"] + w["missing"])
                for k, value in w.items():
                    self.assertEqual("" if value is None else str(value), r[k])
        self.assertFalse(weights)
        for q in self.questions.values():
            for source in ("kew", "z24"):
                windows = q["coverage"][source]
                native, matched = windows["native"], windows["matched"]
                same, extra = windows["same_loci"], windows["extra"]
                self.assertEqual(matched["usable"], same["usable"])
                self.assertEqual(native["usable"], same["usable"] + extra["usable"])
                for name in ("xz", "xy", "yz", "unresolved"):
                    self.assertEqual(native[name], q["weights"][source]["row"][name])
                    self.assertEqual(matched[name], q["weights"][source + "_paired"]["row"][name])
                    self.assertEqual(
                        Fraction(native[name]) * native["usable"],
                        sum(Fraction(r[name]) * r["usable"] for r in (same, extra) if r["usable"]),
                    )
        self.assertEqual(
            [c["coverage"]["z24"]["native"]["direction"] for c in self.sap["cases"]],
            ["mixed", "mixed", "xz", "xz"],
        )
