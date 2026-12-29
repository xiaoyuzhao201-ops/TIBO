"""The second research edition inherits all prior record identities and adds bounded claims."""

import json
import unittest
from fractions import Fraction
from pathlib import Path

from tibo.ledger import Ledger
from tibo.study_followup import FOLLOWUP
from tibo.study_followup_decisions import scope_flags, screen
from tibo.study_followup_material import witness
from tibo.study_followup_scope import analyze, partition
from tibo.study_release import EXPECTED, PUBLIC, load_public, projection

FIXTURES = Path(__file__).parent / "fixtures/tel_followup"
REVERSED = "g33-c2d467617a732679a6a7"
SHARED = "g33-02c3cef1765a40ef9c4f"


class WindowChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads((FIXTURES / "scope.json").read_text())

    def test_denominator_ties_and_no_coverage(self):
        f = self.fixture
        windows, change, examples, rows = analyze(
            "2", f["case"], "0", f["genes"], f["native"], f["common"]
        )
        by = {r["window"]: r for r in windows}
        self.assertEqual([change[w] for w in "NSME"], ["mixed", "xz", "mixed", "single"])
        self.assertEqual(by["N"]["min_xz"], "0.5")
        self.assertEqual(by["M"]["min_xz"], "0.5")
        # The p2 columns use M as the endpoint. N→S has its own explicit column in p3.
        self.assertAlmostEqual(float(change["N_xz"]), 2 / 3 - 5 / 8)
        self.assertAlmostEqual(float(change["S_xz"]), 2 / 3 - 5 / 6)
        self.assertEqual(by["S"]["drop_two"], "lost")
        self.assertEqual(by["E"]["min_xy"], "")
        self.assertFalse(examples or rows)
        windows, *_ = analyze("2", f["case"], "0", f["genes"][:2], f["native"][:2], f["common"][:2])
        by = {r["window"]: r for r in windows}
        self.assertEqual(by["S"]["drop_two"], "too_few")
        self.assertEqual((by["E"]["vote"], by["E"]["xz"]), ("missing", ""))

    def test_subsetting_preserves_every_direction(self):
        f = self.fixture
        for key in ("non_subset", "bad_total"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                partition(f["native"][:1], [f[key]])

    def test_counter_requires_one_row_and_one_direction(self):
        def row(a, b):
            return {k: str(v) for k, v in scope_flags(a, b).items()}

        self.assertEqual(screen([row("xy", "mixed"), row("mixed", "xy")]), "one_scope")
        self.assertEqual(screen([row("xy", "yz")]), "opposite")
        self.assertEqual(screen([row("yz", "yz")]), "counter")
        self.assertEqual(screen([]), "not_challenged")


class FollowupTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ledger = Ledger(release=FOLLOWUP)

    def test_parent_unchanged_no_fabricated_branch_or_event(self):
        d = self.ledger.doc
        old = load_public()
        self.assertEqual(old["release"], PUBLIC)
        root = d["researchBundles"][0]
        self.assertEqual(
            root["parent"], dict(tel=old["tel"], release=PUBLIC, digest=EXPECTED[PUBLIC])
        )
        added = {
            "evidence": 6,
            "sources": 9,
            "memberSets": 3,
            "classifications": 8,
            "studyPlans": 6,
            "evidenceFiles": 82,
        }
        for key, values in old.items():
            if key in ("release", "researchBundles"):
                continue
            if key in added:
                self.assertEqual(len(d[key]) - len(values), added[key])
                self.assertTrue(d[key][: len(values)] == values, key)
            else:
                self.assertTrue(values == d[key], key)
        self.assertEqual(len(d["branchDecisions"]), 11764)
        self.assertFalse(d["events"])
        self.assertEqual(
            sum(r["rowCount"] for r in d["evidenceFiles"] if r["media"] == "tsv"), 5032696
        )
        with self.assertRaises(ValueError):
            projection(dict(d, researchBundles=old["researchBundles"]))

    def test_zero_is_observed_and_missing_has_no_direction(self):
        item = self.ledger.query(REVERSED, gene="5355", sources=True)
        chain = {r["id"] for r in item["sources"]}
        self.assertLessEqual(
            {"lit16.k1", "lit16.k2", "lit16.gpwg", "lit16.g37", "lit16.scope37"}, chain
        )
        scope = item["followup"]["plan.scope37"]
        a, b = [r["panels"] for r in scope["observed"]]
        self.assertIsNone(a["n1"]["counts"])
        self.assertEqual(b["n2"]["counts"], dict(xz=71280, xy=0, yz=0, unresolved=0))
        self.assertEqual(b["m234_2"]["counts"]["xz"], 67188)
        by = {r["window"]: r for r in scope["witnesses"]}
        self.assertEqual([by[w]["vote"] for w in "NSME"], ["xy", "xz", "xz", "xy"])
        self.assertEqual((by["S"]["worst_one"], by["S"]["next_gene"]), ("5355", "5865"))
        self.assertEqual(Fraction(by["S"]["min_one"]), Fraction(1437210776897, 2874401996400))
        self.assertLess(Fraction(by["S"]["min_two"]), Fraction(1, 2))
        self.assertEqual(by["M"]["drop_two"], "lost")
        self.assertEqual(self.ledger.row("scope37.opposed", ["2", REVERSED, "S"])["row"], by["S"])
        self.assertEqual(
            self.ledger.row("scope37.opposed", ["2", "g33-5cbcd632da145842c1b8", "S"])["row"][
                "drop_two"
            ],
            "kept",
        )

    def test_odd_or_even_and_disjoint_material(self):
        result = self.ledger.query(SHARED)["followup"]
        self.assertLessEqual({"plan.g35", "plan.g36", "plan.g37", "plan.scope37"}, set(result))
        scope = result["plan.scope37"]
        shared = [r for r in scope["combined"] if r["mode"] == "34"]
        self.assertEqual(len(shared), 5)
        self.assertTrue(all(r["usable"] == "84" and r["vote"] == "xy" for r in shared))
        self.assertEqual(next(r["half0"] for r in shared if r["panel"] == "4"), "mixed")
        self.assertTrue(
            all(
                r["vote"] == "missing" and r["xy"] == ""
                for r in scope["combined"]
                if r["mode"] != "34"
            )
        )
        z = {r["runs"]: (r["grass"], r["k1"], r["k2"]) for r in scope["focal"] if r["role"] == "z"}
        self.assertEqual(z, {"ERR7599432": ("0", "0", "1"), "SRR16103887": ("1", "0", "0")})

    def test_hydrolea_views_and_witness(self):
        key = "i10-n36051"
        output = self.ledger.query(key)["followup"]
        self.assertEqual(
            (output["plan.g35"]["state"], output["plan.g37"]["state"]), ("uncovered", "counter")
        )
        self.assertEqual(self.ledger.query(key, view="g35.working")["state"], "displayed")
        self.assertEqual(self.ledger.query(key, view="g37.working")["state"], "compatible")
        g38 = output["plan.g38"]
        self.assertEqual((len(g38["primary"]), len(g38["samples"])), (30, 2))
        r = next(self.ledger.rows("g38.witnesses.examples"))
        keys = ("x", "z1", "z2", "y", "d")
        pairs = {int(r[k]): r[k + "_run"] for k in keys}
        arms = {key: {int(r[k]) for k in keys if k.startswith(key)} for key in "xzyd"}
        witness(r, pairs, arms)
        for altered in (dict(r, word="AA"), dict(r, z1_run=r["z2_run"])):
            with self.assertRaises(ValueError):
                witness(altered, pairs, arms)

    def test_g39_necessary_bounds_separate_post_hoc_substitution(self):
        entry = self.ledger.query("i10-n00065")["followup"]["plan.g39"]
        self.assertEqual((len(entry["main"]), len(entry["posthoc"])), (8, 2))
        by = {
            r["layer"]: r
            for r in entry["main"]
            if r["policy"] == "split" and r["treatment"] == "all"
        }
        self.assertEqual([by[k]["ways"] for k in ("working", "strict")], ["64", "512"])
        self.assertEqual([r["ways"] for r in entry["posthoc"]], ["2", "2"])
        x = by["working"]
        a, b = [self.ledger.query(x[k], members=True) for k in ("low", "high")]
        self.assertEqual((x["n_low"], x["n_high"]), ("362", "368"))
        self.assertEqual((a["recordCount"], b["recordCount"]), (576, 582))
        self.assertLess(set(a["records"]), set(b["records"]))
        self.assertFalse(b["followup"]["plan.g39"]["posthoc"])
        for key, options in (
            (x["high"], dict(view="g39.working")),
            ("scope37.opposed", dict(where=("2", REVERSED))),
            ("g37.counts.manifest", dict(where=("2",))),
        ):
            with self.assertRaises(ValueError):
                self.ledger.query(key, **options)
