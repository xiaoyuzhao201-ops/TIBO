import json
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

from tibo.ledger import Ledger
from tibo.study_combinations import COMBINATIONS, LAYERS, CombinationResources
from tibo.study_combinations_checks import Roles, check, five, recovery, roles
from tibo.study_distribution import inputs
from tibo.study_files import fetch
from tibo.study_release import load_public


class CombinationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.book = Ledger(release=COMBINATIONS)

    def test_extension(self):
        for field, old in load_public(release=LAYERS).items():
            if field not in ("release", "researchBundles"):
                new = self.book.doc[field]
                self.assertEqual(new[:len(old)] if isinstance(old, list) else new, old, field)
        self.assertEqual((len(inputs(COMBINATIONS)), len(inputs(COMBINATIONS, True))), (736, 43))
        self.assertFalse(any(p.startswith("site/") for p in inputs(COMBINATIONS)))
        check(CombinationResources())

    def test_axis_zero(self):
        role = "g69.results.roles"
        actual = self.book.row(role, ("strict", "z24-loci", "tbua4c69d61b122ef001e7a"))["row"]
        no = self.book.row(role, ("strict", "z24-loci", ""))["row"]
        self.assertEqual(actual["kew"], "tbm014950")
        self.assertEqual(no["kew"], "")
        self.assertEqual(no["index"], actual["index"])
        summary = list(self.book.rows("g69.results.summary"))
        self.assertEqual(sum(int(r["cases"]) for r in summary), 355680000)
        self.assertEqual(sum(int(r["hard"]) for r in summary), 177818112)
        self.assertTrue(all(r["hard_same"] == "" for r in summary if r["layer"] == "working"))

    def test_minimal_witnesses(self):
        choices = Counter()
        axes = Roles(CombinationResources())
        for r in self.book.rows("g69.witness.states"):
            state, feasible = axes.lookup(r, int(r["step"]))
            self.assertEqual(feasible, r["layer"] == "strict")
            if r["step"] != r["mask"]:
                self.assertEqual((state, r["ways"]), ("", "1"))
            else:
                self.assertEqual(state, "lost")
                choices[r["node"], r["ways"]] += 1
        self.assertEqual(choices, {("i10-n00156", "2"): 4, ("i10-n00092", "2"): 2,
                                   ("i10-n18474", "4"): 1, ("i10-n26684", "2"): 1})
        self.assertTrue(all(r["after_n"] == "0" and r["after"] == "missing"
                            for r in self.book.rows("g69.witness.votes")))

    def test_quintets(self):
        prefix = "2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601 Z full".split()
        r = self.book.row("g82.results.profiles", prefix)["row"]
        self.assertEqual((r["I"], r["left"], r["right"], r["joint"]), ("B", "C", "C", ""))
        for half in ("all", "0", "1"):
            x = self.book.row("g82.independent.withdrawals", [*prefix, "BCC", half])["row"]
            self.assertEqual(Fraction(x["minimum"]) > Fraction(1, 2), half != "1")
            if half == "1":
                self.assertEqual((x["drop_position"], x["drop_locus"]), ("215", "6401"))

    def test_classes_not_weights(self):
        restored = [r for r in self.book.rows("g86.results.changes")
                    if r["action"] == "restore" and r["exact_sets"] == "1"]
        self.assertEqual({r["unit"] for r in restored}, {"tbu5e59939b3b621540a4e7", "tbuaf1d89e41bcf4de3f6fe"})
        self.assertTrue(all(r["exact_counts"] == "0" for r in restored))

    def test_disturbed_counts(self):
        files = CombinationResources()
        read = files.read

        def changed(role):
            for r in read(role):
                if role == "g69.results.summary" and r["layer"] == "working":
                    r["hard_same"] = "0"
                if role == "g82.results.profiles":
                    r["joint"] = "BCC"
                if role == "g86.results.changes":
                    r["target_d5"] = "-1"
                yield r

        with patch.object(files, "read", changed):
            for test, label in ((roles, "G69 stability"), (five, "G82 joint"), (recovery, "G86 target")):
                with self.assertRaisesRegex(ValueError, label):
                    test(files)

    def test_one_field_with_recomputed_table_digest(self):
        variants = Path(__file__).with_name("fixtures") / "tel_combinations.json"
        for role, target, field, before, after, message in json.loads(variants.read_text()):
            with self.subTest(role=role, field=field, target=target):
                files = CombinationResources()
                path, keys = files.files[role]
                raw = fetch(files.base, path)
                lines = raw.decode().splitlines()
                cols = lines[0].split("\t")
                count = 0
                for i in range(1, len(lines)):
                    fields = lines[i].split("\t")
                    if [fields[cols.index(k)] for k in keys] == target:
                        self.assertEqual(fields[cols.index(field)], before)
                        fields[cols.index(field)] = after
                        lines[i] = "\t".join(fields)
                        count += 1
                self.assertEqual(count, 1)
                edited = ("\n".join(lines) + "\n").encode()
                self.assertEqual(len(edited) - len(raw), len(after) - len(before))

                def read(base, name):
                    return edited if name == path else fetch(base, name)

                with patch("tibo.study_files.fetch", read):
                    current = files.describe(role)
                    self.assertNotEqual(current["digest"], self.book.index["file." + role]["digest"])
                    validate = {"g69": roles, "g82": five, "g86": recovery}[role[:3]]
                    with self.assertRaisesRegex(ValueError, message):
                        validate(files)
