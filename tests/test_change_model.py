"""Coordinate, count and state checks on abstract symbols only."""
from copy import deepcopy
import unittest

from jsonschema import Draft202012Validator

from tibo import ROOT
from tibo.change_model import CHANGE_EXTRA, validate_change
from tibo.schema import TYPES
from tibo.validate import read


def span(a, b, sign="+", ref="ref"):
    return dict(reference=ref, start=a, end=b, orientation=sign)


def literal(value):
    return dict(type="literal", value=value)


class ChangeModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        shape = deepcopy(TYPES["change"])
        shape["properties"].update(CHANGE_EXTRA)
        cls.schema = Draft202012Validator({"$defs": TYPES, **shape})

    def setUp(self):
        fixture = read(ROOT / "tests/fixtures/synthetic.tel.json")
        self.base = fixture["changes"][0]
        ref = fixture["references"][0]
        self.index = dict(ref=dict(ref, length=9), alt=dict(ref, id="alt", length=4))

    def check(self, row):
        self.schema.validate(row)
        saved = deepcopy(row)
        validate_change(row, self.index)
        self.assertEqual(saved, row)

    def reject(self, row, reason):
        with self.assertRaisesRegex(ValueError, reason):
            validate_change(row, self.index)

    def test_eight_categories(self):
        self.check(self.base)
        self.check(dict(self.base, kind="insertion", start=1, before=literal("")))
        self.check(dict(self.base, kind="deletion", after=literal("")))
        self.check(dict(self.base, kind="inversion", end=2, orientation="-",
                        before=literal("○◇"), after=literal("◇○")))
        for kind in ("duplication", "translocation"):
            self.check(dict(self.base, kind=kind, destination=span(4, 4, "-", "alt"),
                            after=self.base["before"]))
        self.check(dict(self.base, kind="copy_number", before=literal("10"), after=literal("0")))
        self.check(dict(self.base, kind="rearrangement", segments=[span(2, 3), span(0, 1, "-", "alt")],
                        after=literal("◇○")))

    def test_common_metadata(self):
        for key, value, why in [("start", -1, "coordinates"), ("end", 10, "coordinates"),
                                ("system", "closed", "system"), ("orientation", "?", "orientation"),
                                ("meaning", "unspecified", "meaning"), ("kind", "other", "kind")]:
            self.reject(dict(self.base, **{key: value}), why)
        self.check(dict(self.base, meaning="observed", before={"type": "unknown"}))

    def test_lengths(self):
        self.reject(dict(self.base, kind="insertion"), "insertion span")
        self.reject(dict(self.base, kind="deletion"), "state span")
        self.reject(dict(self.base, after=self.base["before"]), "no change")
        self.reject(dict(self.base, kind="inversion", end=0), "inversion span")
        self.reject(dict(self.base, after=dict(type="partial", known="◇○", detail="test")), "partial span")
        self.reject(dict(self.base, after=dict(type="candidates", values=["◇", "◇◇"])), "state span")
        self.reject(dict(self.base, after=dict(type="interval", min=1, max=2)), "interval span")
        self.check(dict(self.base, kind="insertion", start=1, before=literal(""),
                        after=dict(type="interval", min=1, max=3)))

    def test_destination(self):
        row = dict(self.base, kind="translocation", end=2, before=literal("○◇"), after=literal("○◇"))
        self.reject(row, "destination")
        self.reject(dict(self.base, destination=span(0, 0)), "destination")
        for d, why in [(span(0, 0), "no relocation"), (span(1, 1), "inside"),
                       (span(3, 4), "gap"), (span(5, 5, "+", "alt"), "coordinates"),
                       (span(1, 1, "+", "absent"), "absent")]:
            self.reject(dict(row, destination=d), why)
        self.check(dict(row, kind="duplication", destination=span(2, 2)))
        self.assertFalse(self.schema.is_valid(dict(row, destination=dict(span(0, 0), unknown=True))))

    def test_segments(self):
        row = dict(self.base, kind="rearrangement", end=2, before=literal("○◇"), after=literal("◇○"))
        self.reject(row, "segments")
        self.reject(dict(row, segments=[span(0, 1)]), "multiple")
        self.reject(dict(row, segments=[span(0, 1), span(1, 1)]), "empty")
        self.reject(dict(row, segments=[span(0, 2), span(1, 3)]), "overlapping")
        self.reject(dict(row, segments=[span(0, 1), span(1, 2)]), "unchanged")
        self.reject(dict(row, orientation="-", segments=[span(1, 2, "-"), span(0, 1, "-")]), "unchanged")
        self.check(dict(row, segments=[span(1, 2), span(0, 1)]))
        self.reject(dict(row, segments=[span(1, 3), span(0, 1)]), "state span")
        self.index["alt"]["alphabet"] = "other"
        self.reject(dict(row, segments=[span(0, 1), span(1, 2, "+", "alt")]), "alphabets")

    def test_counts(self):
        row = dict(self.base, kind="copy_number", before=literal("0"), after=literal("12"))
        for value in ("-1", "00", "2.5", "", " 3", "◇"):
            self.reject(dict(row, after=literal(value)), "copy count")
        self.reject(dict(row, after=dict(type="interval", min=0, max=0)), "no change")
        self.reject(dict(row, after=dict(type="interval", min=3, max=1)), "interval")
        self.reject(dict(row, after=dict(type="distribution", weights={"1": 0.2})), "weights")
        self.reject(dict(row, after=dict(type="distribution", weights={"1": 0, "0": 1})), "no change")
        for state in [dict(type="unknown"), dict(type="partial", known="1", detail="test"),
                      dict(type="interval", min=0, max=3), dict(type="candidates", values=["0", "3"]),
                      dict(type="distribution", weights={"0": 0.75, "1": 0.25})]:
            self.check(dict(row, after=state))
