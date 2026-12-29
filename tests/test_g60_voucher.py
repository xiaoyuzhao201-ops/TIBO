"""G60. The historical comparisons must survive missing, repeated and unrelated numbers."""

import json
import unittest
from pathlib import Path

from study.g40.constraints.storage import digest
from study.g60.audit import (
    ECO,
    RESULT,
    adjacent,
    check_boxes,
    jpeg_size,
    namespace,
    page,
    read,
    read_cards,
)


class VoucherTest(unittest.TestCase):
    def test_near(self):
        rows = json.loads(
            (Path(__file__).parent / "fixtures/g60/near.json").read_text()
        )
        counts, hits = adjacent(rows, 100)
        self.assertEqual(counts, [3, 2])
        self.assertEqual([r[1] for r in hits], [3, 7, 11, 9, 5])
        del rows["9"]
        self.assertEqual([r[1] for r in adjacent(rows, 100)[1]], [3, 7, 11, 5])
        with self.assertRaises(ValueError):
            adjacent(rows, 99)

    def test_card(self):
        a = {"image": "a", "barcode": "a", "first": "12", "second": "12"}
        b = dict(a, image="b")
        c = dict(a, image="c", barcode="z", first="", second="")
        self.assertEqual(read_cards([a, b, c]), {"a": 12, "z": None})
        for second in (a, dict(b, first="19"), dict(b, first="19", second="19")):
            with self.assertRaises(ValueError):
                read_cards([a, second])

    def test_scope(self):
        item = {
            "datasetKey": ECO,
            "collectionCode": "Economic Botany",
            "catalogNumber": "45",
            "occurrenceID": "example/K:EBC-000000045",
        }
        self.assertTrue(namespace(item, 45))
        self.assertFalse(namespace(dict(item, collectionCode="Herbarium"), 45))
        with self.assertRaises(ValueError):
            page({"endOfRecords": False, "count": 1, "results": [item]})
        with self.assertRaises(ValueError):
            jpeg_size(b"a")
        with self.assertRaises(ValueError):
            check_boxes({"barcode_box": "0,2,1,9"}, 10, 8)

    def test_receipts(self):
        for r in read(RESULT / "manifest.tsv"):
            self.assertEqual(digest(RESULT / r["file"]), r["sha256"])
        self.assertEqual(
            [x["difference"] for x in read(RESULT / "comparison.tsv")],
            ["349", "", "314", "349", "349"],
        )
