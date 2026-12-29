import unittest
from collections import Counter
from fractions import Fraction
from unittest.mock import patch

from tibo.study_distribution import inputs
from tibo.study_explain import Explanations, QueryError
from tibo.study_layers import LAYERS, RETESTS, LayerResources
from tibo.study_layers_checks import check, layers, materials, states
from tibo.study_release import load_public
from tibo.study_scope import Scope


class LayerTests(unittest.TestCase):
    first = "1.1 z24-contracted i10-n08258 b9f762e6146f2b4b8524f tbm000017".split()
    second = "2.1 z24-contracted i10-n02923 b2e10813dc4f2518755a0 tbm001601".split()

    @classmethod
    def setUpClass(cls):
        cls.scope = Scope()

    def test_prefix(self):
        current = self.scope.book.doc
        for field, values in load_public(release=RETESTS).items():
            if field not in ("release", "researchBundles"):
                actual = current[field]
                self.assertEqual(actual[:len(values)] if isinstance(values, list) else actual, values, field)
        self.assertEqual([r["id"] for r in current["studyPlans"][-4:]],
                         ["plan.g76", "plan.g79", "plan.g80", "plan.g83"])
        self.assertEqual((len(inputs(LAYERS)), len(inputs(LAYERS, delta=True))), (718, 38))
        self.assertFalse(any(p.startswith("site/") for p in inputs(LAYERS)))
        check(LayerResources())

    def test_inclusion_is_unchanged(self):
        prior = Explanations()
        for k in self.scope.table("g76.results.summary"):
            current = self.scope.explain(*k, "1", sources=True)
            self.assertTrue(current["sources"])
            self.assertEqual(current["facts"]["inclusion"], prior.explain("quartet", *k)["facts"])

    def test_no_registration_and_earlier_data(self):
        result = self.scope.explain(*self.first, "6")["facts"]
        self.assertEqual(result["inclusion"]["comparison"]["code"], "no_observations")
        self.assertEqual(result["shell"]["K"]["code"], "no_registration")
        self.assertEqual(result["leaf"]["K"]["value"], "C")
        self.assertEqual(result["equal"]["Z"]["value"], "C")
        missing = "2.1 z24-loci i10-n00496 b49855e3ed099d2c17476 tbm002004 1".split()
        result = self.scope.explain(*missing)["facts"]
        self.assertEqual(result["exclusion"]["code"], "missing_arm")
        self.assertNotIn("leaf", result)

    def test_exact_zero(self):
        site = self.scope.explain(*self.second, "1", position="1", cell="AA")["facts"]["site"]
        self.assertEqual(site["full"]["value"], 1)
        self.assertEqual(site["shell"]["value"], 0)
        self.assertEqual(site["shell"]["code"], "measured_zero")
        k = "2.1 z24-contracted i10-n08258 b5e0c163e91f7a5816aac tbm008235 6".split()
        site = self.scope.explain(*k, position="0")["facts"]["site"]
        self.assertEqual(site["shell"]["code"], "unobserved")
        self.assertIsNone(site["shell"]["value"])
        old = [*self.first]
        old[1] = "z24-loci"
        site = self.scope.explain(*old, "1", position="95")["facts"]["site"]
        self.assertEqual(site["full"]["code"], "missing_file")
        self.assertEqual(self.scope.explain(*self.first, "1", position="1")["facts"]["site"]["full"]["code"],
                         "missing_tip")

    def test_all_joint_cells(self):
        k = [*self.second, "5"]
        shares = Counter()
        for a in "ABCU":
            for b in "ABCU":
                site = self.scope.explain(*k, position="1", cell=a+b)["facts"]["site"]
                for mode in ("leaf", "equal"):
                    shares[mode] += Fraction(site["cumulative"]["value"][mode])
        self.assertEqual(shares, {"leaf": 1, "equal": 1})

    def test_weight_discordance(self):
        counts = Counter()
        for k in self.scope.table("g79.results.profiles"):
            r = self.scope.explain(*k)["facts"]
            if not r["leaf"]["n"]:
                counts["empty"] += 1
            else:
                counts[tuple(all(r[w][s]["value"] == "C" for s in "KZ") for w in ("leaf", "equal"))] += 1
        self.assertEqual(counts, {"empty": 16, (True, True): 1186, (True, False): 48,
                                  (False, True): 35, (False, False): 219})

    def test_bad_keys(self):
        for step, args in (("0", {}), ("99", {}), ("1", {"cell": "CC"}),
                           ("1", {"position": "1", "cell": "XY"}), ("1", {"position": "-1"})):
            with self.assertRaises(QueryError):
                self.scope.explain(*self.first, step, **args)

    def test_tampering(self):
        files = LayerResources()
        read = files.read

        def changed(role):
            for r in read(role):
                if role == "g79.results.profiles":
                    r["leaf_K"] = "A"
                if role == "g80.records":
                    r["match"] = "author_sample"
                if role == "g83.results.preferences":
                    r["either"] = "-1"
                yield r

        with patch.object(files, "read", changed):
            for test, label in ((layers, "G79 matched"), (materials, "G80 borrowing"),
                                (states, "G83 conditional")):
                with self.assertRaisesRegex(ValueError, label):
                    test(files)
