"""G54. Compare singleton scatter, endpoint swaps and integer margins to explicit removal."""

import gzip
import json
import subprocess
import tempfile
import unittest
from collections import Counter
from hashlib import sha256
from pathlib import Path

from study.g40.independent.audit import CELL
from study.g54.independent.check import G54, OUTPUT, compile_worker, exchange, start
from tests.test_g50_independent import FIXTURE, rating, reference
from tibo.quartet_rows import distances, integers
from tibo.systematics import rows


class DeletionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / "median"
        compile_worker(cls.exe)

    def small(self, q, extra, groups, trees, skip=False):
        n = len(trees)
        labels = list(map(str, range(n)))
        data = [distances(integers(t.encode())) for t in trees]
        left, right, c, d = groups
        ref = {tip: tip for group in groups for tip in group}

        def cells(e, t=-1):
            arms = ([e], left + right, c, d) if q == "O" else (left, right, [e], c)
            return [reference(m, [set(a) - {t} for a in arms]) for m in data]

        def grade(raw):
            return rating([(j, labels[j], v[4:]) for j, v in enumerate(raw) if sum(v[4:])])

        entries = [cells(e) for e in extra]
        baseline = [(e, grade(r)) for e, r in zip(extra, entries, strict=True)]
        tape = b"".join(CELL.pack(*r) for locus in zip(*entries, strict=True) for r in locus)
        order = (1, 2, 3) if q == "O" else (3, 0, 1)
        masks = [
            [(sum(r[j] == 1 and bool(sum(r[4:])) for r in records), int(not skip)) for j in order]
            for records in entries
        ]
        expected = {}
        for j, e in enumerate(extra):
            for t in ref:
                verdict = grade(cells(e, t))
                if verdict != baseline[j][1]:
                    expected[j, t] = verdict
        stats = Counter()
        with subprocess.Popen(
            [str(self.exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        ) as job:
            start(job, ref, zip(labels, (x.encode() for x in trees), strict=True), labels)
            result = exchange(job, tape, baseline, masks, (left, right, c), n, q, stats)
            job.stdin.close()
            self.assertEqual(job.wait(), 0)
        self.assertEqual(result, expected)
        return stats

    def test_multifurcations_missing_and_swapped_roles(self):
        groups = [FIXTURE[k] for k in ("L", "R", "C", "D")]
        for q in ("O", "I"):
            for extra in (FIXTURE["extras"][:1], FIXTURE["extras"]):
                with self.subTest(q=q, n=len(extra)):
                    stats = self.small(q, extra, groups, FIXTURE["trees"])
                    self.assertGreater(stats["measured"], 0)

    def test_sole_reference(self):
        groups = [[1], [3], [5], [7]]
        for q in ("O", "I"):
            stats = self.small(q, [10], groups, FIXTURE["trees"])
            self.assertEqual(stats["sole"], 2 if q == "O" else 3)

    def test_fully_undecided_certified(self):
        groups = [FIXTURE[k] for k in ("L", "R", "C", "D")]
        for q in ("O", "I"):
            stats = self.small(q, [10], groups, [FIXTURE["trees"][1]] * 4, skip=True)
            self.assertEqual(stats["expanded"], 0)
            self.assertEqual(stats["certified"], 9 if q == "O" else 6)

    def test_all_production_keys(self):
        meta = json.loads((OUTPUT / "summary.json").read_text())
        with gzip.open(G54 / "scores/changes.tsv.gz", "rb") as f:
            digest = sha256()
            for n, line in enumerate(f):
                digest.update(line)
        self.assertEqual(n, 377299)
        self.assertEqual(meta, {"changed": n, "sha256": digest.hexdigest()})
        result = list(rows(OUTPUT / "panels.tsv.gz"))
        self.assertEqual(sum(int(r["certified"]) + int(r["expanded"]) for r in result), 1128228833)
        self.assertEqual(sum(int(r["changed"]) for r in result), n)


if __name__ == "__main__":
    unittest.main()
