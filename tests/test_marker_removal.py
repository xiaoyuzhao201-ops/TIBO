"""G47. Independent literal leave-two-out checks on small integer profiles."""

import gzip
import json
import subprocess
import unittest
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from tibo import ROOT
from tibo.boundary_counts import CELL
from tibo.marker_counts import CODES, HOME, block, compile_worker, coverage, explicit
from tibo.marker_scores import SCORES, mask, masks, movement
from tibo.systematics import rows

FIX = json.loads((ROOT / "tests/fixtures/g47/deletions.json").read_text())


def direction(series):
    if len(series) < 2:
        return str(len(series))
    for j, label in enumerate("ABC"):
        if all(
            2 * sum(Fraction(v[j], sum(v)) for i, v in series if i != drop) > len(series) - 1
            for drop, _ in series
        ):
            return label
    return "M"


def literal(entries):
    def grade(rows):
        return direction(rows) + "".join(
            direction([(i, v) for i, v in rows if i % 2 == j]) for j in (0, 1)
        )

    original = grade(entries)
    changed = {}
    for i, _ in entries:
        code = grade([(j, v) for j, v in entries if j != i])
        if code != original:
            changed[i] = code
    return original, changed


def pack(s):
    counts = FIX["values"][s]
    return CELL.pack(1, sum(counts), 1, 1, *counts)


class MarkerTests(unittest.TestCase):
    def test_literal_removals(self):
        groups = [list(product(FIX["exhaustive"], repeat=FIX["length"])), FIX["special"]]
        ambiguities = 0
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / "marker"
            compile_worker(exe)
            with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
                try:
                    for q, group in zip(("O", "I"), groups, strict=True):
                        raw = b"".join(
                            pack(s) for column in zip(*group, strict=True) for s in column
                        )
                        size = len(group[0])
                        evaluated = block(job, len(group), size, q, raw)
                        for sequence, (old, changes, ambiguous) in zip(
                            group, evaluated, strict=True
                        ):
                            entries = [
                                (i, FIX["values"][s]) for i, s in enumerate(sequence) if s != "-"
                            ]
                            observed, altered = literal(entries)
                            self.assertEqual(explicit(entries), (observed, altered))
                            self.assertEqual(old[1::2], tuple(CODES[c] for c in observed))
                            self.assertEqual(
                                old[0::2],
                                (
                                    len(entries),
                                    sum(i % 2 == 0 for i, _ in entries),
                                    sum(i % 2 for i, _ in entries),
                                ),
                            )
                            self.assertEqual(changes, altered)
                            ambiguities += ambiguous
                        counts = coverage(job, size)
                        self.assertEqual(
                            counts[int(q == "I")],
                            [sum(s != "-" for s in column) for column in zip(*group, strict=True)],
                        )
                        self.assertEqual(counts[int(q == "O")], [0] * size)
                finally:
                    job.stdin.close()
                self.assertEqual(job.wait(), 0)
        self.assertGreater(ambiguities, 0)

    def test_mask_does_not_double_count(self):
        key = ("n", "b")
        base = {key: FIX["before"]}
        layers = {key: ["working", "strict"]}
        for delta, want in zip(FIX["changes"], (13, None, 10), strict=True):
            results = masks({}, {key: delta}, base, layers)
            self.assertEqual([r["after"] for r in results], [] if want is None else [want, want])
        with self.assertRaises(ValueError):
            mask([-1, 0, 0, 1])
        self.assertEqual(movement("mixed", "A"), "gained")
        self.assertEqual(movement("B", "single"), "lost")

    def test_full_exchange(self):
        body = gzip.decompress((SCORES / "changes.tsv.gz").read_bytes())
        header, *data = body.splitlines(keepends=True)

        def previous_order(row):
            panel, i, _, node, unit, q, _ = row.split(b"\t", 6)
            return (
                (b"z24-loci", b"onekp-loci", b"chen-loci").index(panel),
                node,
                (b"O", b"I").index(q),
                unit,
                int(i),
            )

        prior = json.loads((HOME / "independent/arithmetic.json").read_text())
        self.assertEqual(len(data), 149752)
        self.assertEqual(
            sha256(header + b"".join(sorted(data, key=previous_order))).hexdigest(), prior["sha256"]
        )
        self.assertEqual(sum(1 for _ in rows(SCORES / "blocks.tsv.gz")), 29768)
        self.assertFalse(any(r["type"] == "switch" for r in rows(SCORES / "transitions.tsv.gz")))
        markers = list(rows(SCORES / "markers.tsv.gz"))
        self.assertEqual(len(markers), 1768)
        self.assertEqual(sum(r["blocks"] != "0" for r in markers), 587)
