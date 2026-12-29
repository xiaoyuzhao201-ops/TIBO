import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from unittest import TestCase

from tibo.marine_recovery import HOME, ROOT, TARGET, reload_domains, rows


class MarineRecovery(TestCase):
    def test_conditions(self):
        path = HOME / "results"
        for name, digest in json.loads((path / "manifest.json").read_text()).items():
            self.assertEqual(sha256((path / name).read_bytes()).hexdigest(), digest)
        cases = list(rows(path / "changes.tsv"))
        self.assertEqual(len(cases), 151)
        self.assertEqual(len({(r["unit"], r["policy"], r["action"]) for r in cases}), 151)
        for policy, n, success in [("no_same_name", 26, (2, 0)), ("direct", 45, (0, 7))]:
            active = [r for r in cases if r["policy"] == policy]
            self.assertEqual(
                Counter(r["action"] for r in active),
                {"restore": n, "reverse": n, "mask_native": sum(success)},
            )
            for action, total in zip(["restore", "reverse"], success, strict=True):
                self.assertEqual(sum(int(r["hit"]) for r in active if r["action"] == action), total)
            for r in active:
                self.assertEqual(
                    int(r["hit"]), int(r["target_d4"]) == 0 and int(r["target_d5"]) > 0
                )
                self.assertEqual(int(r["added"]), int(r["d5"]) - int(r["d4"]))
                if r["action"] != "mask_native":
                    self.assertEqual(r["exact_counts"], "0")

    def test_anchor_symmetry(self):
        records = {"tbm014956", "tbm014957"}
        units = {
            r["unit"] for r in rows(HOME / "results/candidates.tsv") if r["records"] in records
        }
        self.assertEqual(len(units), 2)
        for tag, s in reload_domains():
            if tag in ("d4", "d5"):
                self.assertEqual({s.anchors[u] for u in units}, {"i10-n00092"})
        data = [
            r
            for r in rows(ROOT / "study/g83/results/spectrum.tsv")
            if r["policy"] == "native" and r["profile"] == "d5"
        ]
        trees = sum(int(r["count"]) for r in data)
        target = next(int(r["count"]) for r in data if (int(r["score"]), r["optima"]) == TARGET)
        self.assertEqual(Fraction(target, trees), Fraction(608, 20400765))
        for action in ("restore", "reverse", "mask_native"):
            cases = [
                r
                for r in rows(HOME / "results/changes.tsv")
                if r["policy"] == "no_same_name" and r["action"] == action and r["unit"] in units
            ]
            self.assertEqual(len(cases), 2)
            self.assertEqual(len({(r["sha_d4"], r["sha_d5"]) for r in cases}), 1)
            if action == "restore":
                self.assertEqual(
                    Fraction(int(cases[0]["target_d5"]), trees), Fraction(608, 18000675)
                )
                self.assertEqual(cases[0]["exact_sets"], "1")
