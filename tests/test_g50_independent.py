"""G50. Check all ordered small-tree quartets including focal self-removal."""

import io
import json
import subprocess
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

from study.g50.independent.count import CELL, HERE, compile_cpp, rows, run
from study.g50.independent.exchange import exchange
from study.g50.independent.grade import grades
from study.g50.independent.grade import run as compare
from tibo import ROOT
from tibo.optional_scores import classify
from tibo.quartet_rows import direction, distances, integers

FIXTURE = json.loads((ROOT / "tests/fixtures/g50_independent/trees.json").read_text())


def reference(matrix, groups):
    actual = [matrix.keys() & set(g) for g in groups]
    counts = Counter(direction(matrix, *tips) for tips in product(*actual))
    return (*map(len, actual), *(counts[k] for k in range(4)))


def rating(entries):
    _, parts = classify(entries)
    return tuple(z for r in parts for z in (r["n"], r["vote"]))


class HeldOut(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.folder = Path(tmp.name)
        for cmd in ("challenge", "grade", "exchange"):
            compile_cpp(cmd, cls.folder / cmd)
        d = FIXTURE
        l, r, c, outer, tests, trees = (d[k] for k in ("L", "R", "C", "D", "tests", "trees"))
        lines = []
        for group in (l + r + c + outer, l, r, c, tests):
            lines.append(" ".join(map(str, [len(group), *group])))
        lines.insert(1, "1")
        lines.extend(f"{i} {tree}" for i, tree in enumerate(trees))
        buf = io.BytesIO(
            subprocess.check_output(
                [str(cls.folder / "challenge")], input=("\n".join(lines) + "\n").encode()
            )
        )
        cls.n = len(trees)
        cls.w = len(tests)
        cls.data = [bytearray(), bytearray()]
        cls.series = []
        for i, tree in enumerate(trees):
            if buf.readline() != (str(i) + "\n").encode():
                raise ValueError("locus order")
            matrix = distances(integers(tree.encode()))
            result = []
            for q in range(2):
                raw = buf.read(len(tests) * CELL.size)
                cls.data[q].extend(raw)
                for e, observed in zip(tests, CELL.iter_unpack(raw), strict=True):
                    groups = (
                        ([e], set(l + r) - {e}, set(c) - {e}, set(outer) - {e})
                        if not q
                        else (set(l) - {e}, set(r) - {e}, [e], set(c) - {e})
                    )
                    result.append((observed, reference(matrix, groups)))
            cls.series.append(result)
        if buf.read():
            raise ValueError("extra cells")

    def test_all_ordered_quartets(self):
        for marker in self.series:
            for actual, expected in marker:
                self.assertEqual(actual, expected)

    def test_all_four_grades(self):
        with subprocess.Popen(
            [str(self.folder / "grade")], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        ) as job:
            observed = list(grades(job, self.w, self.n, self.data, Counter()))
            job.stdin.close()
            self.assertEqual(job.wait(), 0)
        steps = []
        for j in range(self.w):
            series = [[], [], [], []]
            for i, marker in enumerate(self.series):
                duo = [marker[j + self.w * q][1][4:] for q in (0, 1)]
                for q, votes in enumerate(duo):
                    if sum(votes):
                        series[q].append((i, str(i), votes))
                        if sum(duo[1 - q]):
                            series[q + 2].append((i, str(i), votes))
            steps.extend(map(rating, series))
        self.assertEqual(observed, steps)

    def test_symmetry_rejects_incomplete_D(self):
        labels = "".join(next(k for k in "LRCD" if tip in FIXTURE[k]) for tip in FIXTURE["tests"])
        with subprocess.Popen(
            [str(self.folder / "exchange")], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        ) as job:
            outer = dict(exchange(job, labels, "O", self.n, self.data[0]))
            inner = dict(exchange(job, labels, "I", self.n, self.data[1]))
            job.stdin.close()
            self.assertEqual(job.wait(), 0)
        self.assertGreater(outer["D0"]["partial"], 0)
        self.assertGreater(outer["D0"]["checked"], 0)
        self.assertTrue(all(r["partial"] == 0 for r in inner.values()))
        self.assertGreater(outer["A"]["U"], 0)

    def test_ledger_and_readout(self):
        run()
        compare()
        cases = list(rows(HERE / "sole/profiles.tsv.gz"))
        self.assertEqual(len(cases), 555)
        for r in cases:
            self.assertEqual(r["before_o_n"], r["after_o_n"])
            self.assertEqual(r["before_o_vote"], r["after_o_vote"])
            self.assertEqual([r["after_" + q + "_n"] for q in ("i", "co", "ci")], ["0"] * 3)


if __name__ == "__main__":
    unittest.main()
