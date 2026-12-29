"""G52 empirical invariants, original constraints and realizable whole-tree extensions."""

import csv
import unittest
from collections import Counter
from fractions import Fraction
from math import prod

from tibo.early_decisions import source
from tibo.root_domains_input import CATALOG, STUDY
from tibo.root_domains_read import query
from tibo.systematics import rows


def data(table):
    return rows(source(CATALOG, table + ".tsv.gz"))


class RootMemberships(unittest.TestCase):
    def test_baseline_order_constraints_are_material(self):
        signed = Counter()
        terms = Counter()
        for r in data("terms"):
            terms[r["layer"]] += 1
            self.assertEqual(int(r["sign"]), (-1) ** r["mode"].count("B"))
            signed[r["layer"]] += int(r["sign"]) * int(r["placements"])
        self.assertEqual(terms, {"working": 9, "strict": 81})
        fractions = {"working": Fraction(7, 8), "strict": Fraction(5797, 10800)}
        for r in data("baseline"):
            self.assertEqual((r["cross_edges"], r["cross_siblings"]), ("0", "0"))
            m = int(r["placements"])
            self.assertEqual(signed[r["layer"]], m)
            self.assertEqual(Fraction(m, int(r["uncoupled"])), fractions[r["layer"]])
            self.assertEqual(int(r["all_layouts"]), m * (1 << int(r["root_blocks"])))
        self.assertEqual(
            Counter((r["layer"], r["owners"]) for r in data("root_options")),
            {("working", "i10-n00065"): 81, ("strict", "i10-n00065"): 130},
        )

    def test_complete_root_membership_is_not_just_a_count(self):
        membership = Counter()
        groups = Counter()
        identifiers = set()
        for r in data("roots"):
            identifiers.add((r["layer"], r["id"]))
            k = r["layer"], int(r["count"])
            membership[k] += 1
            groups[r["layer"], int(r["units"])] += 1
            self.assertEqual(len(r["panels"].split(",")), k[1])
            self.assertEqual(
                len(set(filter(None, r["extra_units"].split(",")))) + 362, int(r["units"])
            )
            self.assertEqual(
                len(set(filter(None, r["extra_records"].split(",")))) + 576, int(r["records"])
            )
        self.assertEqual(len(identifiers), 576)
        self.assertEqual(
            membership,
            {("working", 5): 62, ("working", 6): 2, ("strict", 5): 510, ("strict", 6): 2},
        )
        self.assertEqual((groups["strict", 367], groups["working", 365]), (112, 20))
        self.assertEqual(groups["strict", 372], 1)

    def test_projections_keep_identity_and_full_extent(self):
        expected = {}
        for r in data("conditions"):
            self.assertEqual(r["roots"], r["ways"])
            self.assertEqual(r["full_feasible"], "1" if r["layer"] == "strict" else "0")
            expected[r["layer"], r["panel"]] = int(r["roots"])
        counts = Counter()
        for r in data("projections"):
            counts[r["layer"], r["panel"]] += 1
            self.assertEqual(
                (r["lost"], r["added"], r["changed"], r["extensions"]), ("0", "0", "", "1")
            )
            self.assertEqual(
                {r["placements"], r["projected"], r["original"], r["shared"]}, {r["original"]}
            )
        self.assertEqual(counts, expected)
        self.assertEqual(sum(counts.values()), 2884)
        for r in data("fibers"):
            self.assertEqual(int(r["extensions"]), expected[r["layer"], r["panel"]])
            self.assertEqual(int(r["placements"]), int(r["projected"]) * int(r["extensions"]))

    def test_common_root_comparison_reconciles_with_tel_positions(self):
        whole = [r for r in data("comparison") if r["panels"].count(",") == 5]
        self.assertEqual(len(whole), 2)
        with (STUDY / "tel_positions" / "extension.tsv").open() as f:
            earlier = {r["layer"]: r for r in csv.DictReader(f, delimiter="\t")}
        for r in whole:
            old = earlier[r["layer"]]
            self.assertEqual(r["shared_roots"], "2")
            self.assertEqual(r["common_root_projected"], old["projected"])
            self.assertEqual(r["any_root_projected"], old["projected"])
            self.assertEqual(
                int(r["placements"]), int(old["low_placements"]) + int(old["high_placements"])
            )
        self.assertEqual(
            Counter((r["layer"], r["missing"], r["common_external"]) for r in data("intersection")),
            {("working", "0", "1"): 652, ("strict", "0", "1"): 5132},
        )
        exterior = {(r["layer"], r["panels"]): r for r in data("exterior")}
        self.assertEqual(exterior["working", "g40"]["must_add"], "11")
        self.assertEqual(exterior["strict", "g40"]["must_add"], "0")
        self.assertEqual({r["common"] for r in exterior.values()}, {"1"})

    def test_actual_named_layout_and_contextual_absence(self):
        sample = query("strict", "g40", "high", at=("b91806b913ecd9d48000d", "i10-n00065"))
        tree = sample["example"]
        self.assertEqual((tree["units"], tree["records"]), (372, int(sample["root"]["records"])))
        self.assertTrue(tree["full_assignment"])
        self.assertEqual(tree["positions"]["b91806b913ecd9d48000d"], "i10-n00065")
        self.assertEqual(
            prod(int(r["n"]) for r in sample["blocks"]), int(sample["case"]["placements"])
        )
        missing = query("strict", "onekp-uncontracted", sample["root"]["id"])
        self.assertFalse(missing["applicable"])
        self.assertFalse({"blocks", "case", "projection", "example"} & missing.keys())
        with self.assertRaises(ValueError):
            query("strict", "onekp-uncontracted", sample["root"]["id"], example=True)
