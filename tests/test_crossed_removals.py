"""G49. Falsify copying a marginal edit, then test the actual crossed exchange."""

import gzip
import json
import unittest
from collections import Counter, defaultdict
from hashlib import sha256

from tibo import ROOT
from tibo.boundary_input import SOURCES
from tibo.crossed_scores import (
    REPLACE,
    SCORES,
    TREATMENTS,
    Contribution,
    merged,
    relevant,
)
from tibo.marker_scores import masks
from tibo.systematics import rows

FIX = json.loads((ROOT / "tests/fixtures/g49/sources.json").read_text())


class CrossedTests(unittest.TestCase):
    def test_remerge_cannot_copy_the_primary_edit(self):
        key = ("n", "b")
        layers = {key: ["working"]}

        def apply(treatment, change):
            values = [FIX["panels"][relevant(treatment, p)] for p in SOURCES]
            support = merged(Contribution({key: part}, [], []) for part in values)
            return [(r["before"], r["after"]) for r in masks({}, {key: change}, support, layers)]

        self.assertEqual(apply("g40", FIX["delete"]), [(10, 0)])
        self.assertEqual(apply("onekp-uncontracted", FIX["delete"]), [])
        self.assertEqual(apply("chen-contracted", FIX["delete"]), [(15, 5)])
        self.assertEqual(apply("g40", FIX["added"]), [(10, 15)])
        self.assertEqual(apply("z24-raw", FIX["added"]), [])
        with self.assertRaises(ValueError):
            relevant("z24-raw", "z24-retained")

    def test_panel_scope_and_real_crossings(self):
        positions = Counter()
        support = defaultdict(dict)
        for r in rows(SCORES / "markers.tsv.gz"):
            t, p = r["treatment"], r["panel"]
            self.assertEqual(relevant(t, p), r["actual"])
            positions[t] += 1
        self.assertEqual(positions, {t: 1768 for t in TREATMENTS})
        for r in rows(SCORES / "blocks.tsv.gz"):
            k = tuple(r[f] for f in ("panel", "position", "locus", "layer", "node", "block"))
            t = r["treatment"]
            self.assertNotEqual(r["before"], r["after"])
            self.assertNotIn(k, support[t])
            support[t][k] = r["before"], r["after"]
        self.assertEqual(
            [len(support[t]) for t in TREATMENTS], [29768, 29998, 30956, 30891, 29235, 29768]
        )
        base = support["g40"]
        for treatment, panel in REPLACE.items():
            for k in base.keys() | support[treatment].keys():
                if k[0] != panel:
                    self.assertEqual(base.get(k), support[treatment].get(k))
        self.assertNotEqual(base, support["z24-raw"])

    def test_omission_exchange(self):
        data = gzip.decompress((SCORES / "changes.tsv.gz").read_bytes())
        header, *lines = data.splitlines(keepends=True)
        order = tuple(k.encode() for k in REPLACE)

        def key(row):
            p, j, _, node, u, q, _ = row.split(b"\t", 6)
            return order.index(p), node, (b"O", b"I").index(q), u, int(j)

        normalized = sha256(header + b"".join(sorted(lines, key=key))).hexdigest()
        self.assertEqual(len(lines), 424452)
        self.assertEqual(
            normalized, "ecaaafb0f02e24947dcbd58a0bd27d977740efc2657e3745ff45d757d55809d4"
        )
