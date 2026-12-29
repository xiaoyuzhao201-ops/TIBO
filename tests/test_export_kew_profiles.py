"""Read-only portal checks against TEL, integer counts and four-tip witnesses."""

import gzip
import json
import re
import unittest
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from unittest.mock import patch

from tools import export_kew_profiles as portal

Q = "g33-e951c44c1b2590d269b8"
LABELS = ["xz", "xy", "yz", "u"]


def listed(ids):
    return ",".join(map(str, sorted(ids)))


def digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def resolve(tree, row):
    """A two-leaf clade in a rooted four-tip witness identifies its unrooted split."""
    names = {row[c]: c for c in "xzyd"}
    answers = set()
    for a, b in re.findall(r"\((\d+),(\d+)\)", tree):
        pair = {names[int(a)], names[int(b)]}
        if "d" in pair:
            pair = set("xzyd") - pair
        answers.add("".join(sorted(pair)))
    if len(answers) > 1 or set(map(int, re.findall(r"\d+", tree))) != set(names):
        raise ValueError("invalid witness")
    return answers.pop() if answers else "u"


def vote(cells):
    if len(cells) < 2:
        return "single" if cells else "missing"
    for i, label in enumerate(LABELS[:3]):
        rates = [Fraction(r[i], sum(r)) for r in cells]
        if 2 * (sum(rates) - max(rates)) > len(rates) - 1:
            return label
    return "mixed"


class KewProfiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = portal.export()
        cls.main = cls.files["kew33"]
        cls.arms = cls.files["kew33-arms"]
        cls.genes = cls.main["genes"]
        cls.moves = cls.files["kew34"]
        cls.early = cls.files["kew36"]
        with gzip.open("study/tel16/public.tel.json.gz", "rt", encoding="utf-8") as stream:
            tel = json.load(stream)
        cls.panels = tel["quartetPanels"]
        cls.transitions = tel["quartetTransitions"]

    def test_public_files(self):
        self.assertEqual(len(self.files), 7)
        for name, data in self.files.items():
            raw = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
            self.assertLess(len(gzip.compress(raw, 7, mtime=0)), 2_500_000, name)
            self.assertEqual(data["version"], "g20261227." + name[3:5])
            self.assertNotIn("trees.tsv.gz", raw.decode())
        for table in (self.main, self.moves, self.early):
            for key, path in table["sources"].items():
                if key not in ("attribution", "citation", "tables"):
                    self.assertTrue(Path(path).is_file(), path)
        with patch.dict(portal.PIN, {"g33/counts": "0" * 64}):
            with self.assertRaisesRegex(ValueError, "inventory"):
                portal.export()

    def test_all_partitions_and_profiles(self):
        pool = set(map(int, self.arms["pairs"]))
        self.assertEqual(len(pool), 7239)
        self.assertEqual(len(self.panels), 2837)
        for r in self.panels:
            key = r["id"]
            q = self.main["tests"][key]
            p = self.arms["tests"][key]
            groups = {z: set(p[z]) for z in "xzyd"}
            if p["mode"] == "exclude":
                groups["d"] = pool.difference(*groups.values())
            self.assertEqual([len(g) for g in groups.values()], [q[z] for z in "xzyd"])
            sig = digest("|".join(listed(g) for g in groups.values()))
            self.assertEqual(sig, r["digest"])
            self.assertEqual(key, "g33-" + sig[:20])
            detail = self.files["kew33-detail"]["tests"][key]
            pattern = detail["coverage"]["pattern"]
            self.assertEqual(len(pattern), 353)
            self.assertEqual(len(r["windows"]), 8)
            for w in r["windows"]:
                window, side = w["window"], w["side"]
                out = q["panels"][window][side]
                self.assertEqual(
                    out, dict(vote=w["direction"], usable=w["usable"], half0=w["even"],
                              n0=w["nEven"], half1=w["odd"], n1=w["nOdd"])
                )
                extra = "BK" if side == "left" else "BZ"
                codes = {"M": "M", "S": "M", "E": extra, "N": "M" + extra}[window]
                for i in (0, 1):
                    self.assertEqual(out["n" + str(i)], sum(pattern[i::2].count(c) for c in codes))
                values = detail["panels"][window][side]
                if not out["usable"]:
                    self.assertEqual(out["vote"], "missing")
                    self.assertIsNone(values["xz"])
                else:
                    self.assertAlmostEqual(sum(values[k] for k in ("xz", "xy", "yz", "unresolved")), 1)
                self.assertEqual(values["min_xz"] is None, out["usable"] < 2)

    def test_cases_and_retained(self):
        cases = Counter()
        targets = defaultdict(set)
        for node, result in self.main["nodes"].items():
            self.assertEqual(len(result["cases"]), result["opponents"])
            for case in result["cases"]:
                cases["comparisons"] += 1
                cases["original"] += len(case["published"])
                cases["empty"] += case["common"] is None
                for ref in case["published"]:
                    self.assertEqual(self.main["published"][ref]["sha256"], case["b_sha256"])
                for zone, dim in zip(("base", "a", "b", "common"), ("d", "da", "db", "c")):
                    key = case[zone]
                    if key:
                        targets[key].add(node)
                        self.assertEqual(self.main["tests"][key]["d"], case[dim])
                    else:
                        self.assertEqual((zone, case[dim]), ("common", 0))
                main = {case[k] for k in ("base", "a", "b")}
                flags = {self.main["tests"][key][w + "_" + s]
                         for key in main for w in "MN" for s in ("left", "right")}
                expected = "counter" if flags & {"xy", "yz"} else (
                    "supports" if flags == {"xz"} else "insufficient"
                )
                self.assertEqual(case["MN"], expected)
        self.assertEqual(cases, dict(comparisons=1064, original=1176, empty=428))
        self.assertEqual(targets, {k: set(v["nodes"]) for k, v in self.main["tests"].items()})
        retained = {k for k, v in self.main["nodes"].items() if v["retained"] and v["MN_strict"]}
        self.assertEqual(retained, set(self.main["retained"]))
        winners = [self.main["nodes"][k] for k in retained]
        self.assertEqual(Counter(r["MN"] for r in winners), {"supports": 18, "not_tested": 20})
        self.assertEqual(Counter(r["g28_strict"] for r in winners), {"one": 10, "many": 27, "none": 1})

    def test_joint_transitions_and_witnesses(self):
        self.assertEqual(self.moves["order"], {"left": "4.0", "right": "3.0"})
        self.assertEqual(len(self.transitions), 50)
        self.assertEqual(self.moves["nodes"], self.early["nodes"])
        total = 0
        for r in self.transitions:
            key = r["test"]
            q = self.moves["tests"][key]
            grid = self.files["kew34-loci"]["tests"][key]
            self.assertEqual(q["contexts"], self.early["tests"][key]["contexts"])
            for ctx in q["contexts"]:
                case = next(c for c in self.main["nodes"][ctx["node"]]["cases"]
                            if c["b_sha256"] == ctx["b_sha256"])
                self.assertEqual(case[ctx["zone"]], key)
                self.assertEqual(case["published"], ctx["branch"])
            self.assertEqual(set(grid), set(self.genes))
            for entry in grid.values():
                self.assertEqual(prod(entry[:4]), sum(entry[4:]))
            self.assertEqual(q["counts"], list(map(sum, zip(*(v[4:] for v in grid.values())))))
            self.assertEqual(sum(q["counts"]), r["choices"])
            total += r["choices"]
            for name in ("stable", "switched"):
                self.assertEqual(q[name + "_count"], r[name])
            cells = [grid[g][4:] for g in self.genes if all(grid[g][:4])]
            self.assertEqual(len(cells), q["usable"])
            self.assertEqual(vote([[sum(row[i:i + 4]) for i in range(0, 16, 4)] for row in cells]), q["M_left"])
            self.assertEqual(vote([[sum(row[i::4]) for i in range(4)] for row in cells]), q["M_right"])
            if q["M_opposed"]:
                index = LABELS.index(q["M_left"]) * 4 + LABELS.index(q["M_right"])
                direct = [Fraction(row[index], sum(row)) for row in cells]
                self.assertAlmostEqual(q["actual"], float(sum(direct) / len(cells)))
                self.assertEqual(q["actual_count"], q["counts"][index])
            else:
                self.assertIsNone(q["actual_count"])
                self.assertIsNone(q["actual"])
            witness = q["first"]
            self.assertEqual(witness["gene"], r["first"]["locus"])
            self.assertEqual([witness[z + "_run"] for z in "xzyd"], r["first"]["runs"])
            for side in ("left", "right"):
                self.assertEqual(resolve(witness[side + "_tree"], witness), witness[side])
            self.assertNotEqual(witness["left"], witness["right"])
        self.assertEqual(total, 31_008_734_433)
        self.assertEqual(self.moves["tests"][Q]["actual_count"], 55)
        self.assertEqual(self.files["kew34-loci"]["tests"][Q]["4471"][1], 0)
        self.assertEqual(self.moves["tests"][Q]["first"]["gene"], "5271")

    def test_earlier_windows_against_locus_counts(self):
        data = self.files["kew36-loci"]
        baseline = self.files["kew34-loci"]["tests"]
        self.assertEqual(data["codes"], dict(zip("ABCU", LABELS)))
        self.assertEqual(set(data["tests"]), set(baseline))
        self.assertEqual(set(data["modes"]), {"134", "234", "1234", "234x", "1234x"})
        for mode, meta in data["modes"].items():
            versions = meta["order"]
            self.assertEqual(versions[-2:], ["3.0", "4.0"])
            self.assertEqual(len(data["missing"][mode]), 353 - meta["files"])
            status = Counter()
            for key, by_mode in data["tests"].items():
                result = self.early["tests"][key]["windows"][mode]
                self.assertEqual((result["M3"], result["M4"]),
                                 (self.moves["tests"][key]["M_right"], self.moves["tests"][key]["M_left"]))
                status[result["status"]] += 1
                if not result["usable"]:
                    self.assertEqual(result["status"], "missing")
                grid = by_mode[mode]
                self.assertEqual(set(grid), set(self.genes) - data["missing"][mode].keys())
                margins = defaultdict(list)
                for i, gene in enumerate(self.genes):
                    if gene not in grid:
                        continue
                    x, z, y, d, text = grid[gene]
                    self.assertEqual(text is not None, bool(x * z * y * d))
                    if text is None:
                        continue
                    # Last pair of letters is 3->4. G34 rows are 4->3.
                    table = [0] * 16
                    per_version = [[0] * 4 for _ in versions]
                    for item in text.split(","):
                        word, n = item.split(":")
                        codes = ["ABCU".index(ch) for ch in word]
                        table[4 * codes[-1] + codes[-2]] += int(n)
                        for j, code in enumerate(codes):
                            per_version[j][code] += int(n)
                    self.assertEqual(sum(table), x * z * y * d)
                    self.assertTrue(all(a <= b for a, b in zip(table, baseline[key][gene][4:])))
                    for v, vec in zip(versions, per_version):
                        margins[v].append((i, vec))
                for v in versions:
                    p = result["profiles"][v]
                    self.assertEqual(len(margins[v]), result["usable"])
                    self.assertEqual(p["vote"], vote([row for _, row in margins[v]]))
                    for j in (0, 1):
                        half = [row for i, row in margins[v] if i % 2 == j]
                        self.assertEqual(p["half" + str(j)], vote(half))
                        self.assertEqual(p["n" + str(j)], len(half))
            self.assertEqual(status, self.early["summary"][mode]["all_by_status"])

    def test_all_four_version_examples(self):
        cases = self.early["tests"][Q]["examples"]
        self.assertEqual(len(cases), 45)
        words = Counter()
        for case in cases:
            for j, code in enumerate(case["word"], 1):
                self.assertEqual(resolve(case["tree" + str(j)], case), self.early["codes"][code])
            for z in "xzyd":
                record = self.arms["pairs"][str(case[z])]
                self.assertEqual(case["records"][z], record["record"])
                self.assertEqual(case[z + "_run"], record["runs"])
            words[case["gene"], case["word"]] += 1
        self.assertEqual(words, {
            ("5271", "BBBA"): 15, ("6003", "BBBA"): 14, ("6003", "BBBC"): 1,
            ("7028", "ABUA"): 1, ("7028", "ACUC"): 14,
        })
        r = self.early["tests"][Q]["windows"]["1234"]
        self.assertEqual((r["status"], r["k1"], r["k2"], r["k3"], r["k4"]),
                         ("lost", "mixed", "xy", "mixed", "mixed"))
