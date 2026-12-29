"""The p8 increment, simultaneous choices and rejection of one-field variants."""

import json
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from study.tel_memberships.extend import project
from tibo.ledger import Ledger
from tibo.study_clade_checks import changed_profiles, operations, outcomes, witnesses
from tibo.study_distribution import inputs
from tibo.study_files import fetch
from tibo.study_memberships import MEMBERSHIPS, PROJECTIONS, MembershipResources
from tibo.study_memberships_checks import domains, extensions, joint, release_options
from tibo.study_release import load_public


class MembershipTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.book = Ledger(release=MEMBERSHIPS)
        files = MembershipResources()
        cls.actions, cls.clades, cls.axes, cls.strata = operations(files)
        cls.prior, cls.scope, cls.targets, cls.blocks = domains(files)
        cls.patterns, cls.before = joint(files, cls.prior, cls.targets, cls.blocks)

    def test_extension(self):
        for field, old in load_public(release=PROJECTIONS).items():
            if field not in ("release", "researchBundles"):
                new = self.book.doc[field]
                self.assertEqual(
                    new[: len(old)] if isinstance(old, list) else new, old, field
                )
        self.assertEqual(
            (len(inputs(MEMBERSHIPS)), len(inputs(MEMBERSHIPS, True))), (785, 64)
        )
        self.assertFalse(any(p.startswith("site/") for p in inputs(MEMBERSHIPS)))
        files = MembershipResources()
        self.assertEqual(len(files.added), 37)
        changed_profiles(files, self.actions)
        outcomes(files, self.clades, self.axes, self.strata)
        witnesses(files, self.actions, self.clades)
        release_options(files)
        extensions(
            files, self.prior, self.scope, self.targets, self.patterns, self.before
        )

    def test_witness_denominators(self):
        rows = list(self.book.rows("g72.results.counterexamples"))
        self.assertEqual(len(rows), 295)
        self.assertEqual(len({r["clade"] for r in rows}), 210)
        for l, expected in (("working", (85, 44, 70)), ("strict", (210, 97, 169))):
            section = [r for r in rows if r["layer"] == l]
            self.assertEqual(
                (
                    len(section),
                    len({r["node"] for r in section}),
                    len({r["clade"] for r in section}),
                ),
                expected,
            )
        self.assertEqual(
            Counter(r["coverage"] for r in self.book.rows("g72.witness.votes")),
            {"measured": 21, "empty_role": 567},
        )
        self.assertEqual(
            Counter(
                r["method"]
                for r in self.book.rows("g72.independent.materials.profiles")
            ),
            {"baseline": 279, "empty_role": 413, "recount": 11},
        )
        self.assertEqual(
            sum(1 for _ in self.book.rows("g72.independent.materials.markers")), 3883
        )

    def test_simultaneous(self):
        for prior, expected in (
            (False, (614656, 13152225159500)),
            (True, (1, 10058137603052)),
        ):
            result = project(prior=prior, book=self.book)
            self.assertEqual((result["g91"], result["g94"]), expected)
        for a, b, expected in (
            ("1", "0", (26, 78501)),
            ("2", "0", (26, 67267)),
            ("4", "0", (26, 80556)),
            ("8", "0", (26, 78364)),
            ("0", "0", (1, 137)),
            ("0", "1", (0, 0)),
        ):
            result = project(
                [("i10-n00037", a), ("i10-n00038", b)], book=self.book, sources=True
            )
            self.assertTrue(result["sources"])
            self.assertEqual((result["g91"], result["g94"]), expected)
        for s in ("0", "1"):
            self.assertGreater(project([("i10-n00038", s)], book=self.book)["g91"], 0)
        with self.assertRaisesRegex(ValueError, "unknown node or mask"):
            project([("i10-n00037", "16")], book=self.book)
        with self.assertRaisesRegex(ValueError, "duplicate node"):
            project([("i10-n00037", "0"), ("i10-n00037", "1")], book=self.book)

    def validate_section(self, files, role):
        if role.startswith("g72.results"):
            outcomes(files, self.clades, self.axes, self.strata)
        elif role.startswith("g72."):
            witnesses(files, self.actions, self.clades)
        elif role.startswith("g88."):
            release_options(files)
        elif role.startswith("g91."):
            joint(files, self.prior, self.targets, self.blocks)
        else:
            extensions(
                files, self.prior, self.scope, self.targets, self.patterns, self.before
            )

    def test_single_field_variants(self):
        variants = Path(__file__).with_name("fixtures") / "tel_memberships.json"
        for role, target, field, before, after, message in json.loads(
            variants.read_text()
        ):
            with self.subTest(role=role, field=field):
                files = MembershipResources()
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

                def read(base, name, edited=edited, path=path):
                    return edited if name == path else fetch(base, name)

                with patch("tibo.study_files.fetch", read):
                    self.assertNotEqual(
                        files.describe(role)["digest"],
                        self.book.index["file." + role]["digest"],
                    )
                    with self.assertRaisesRegex(ValueError, message):
                        self.validate_section(files, role)
