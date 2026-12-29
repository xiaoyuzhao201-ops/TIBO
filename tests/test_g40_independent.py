"""Independent G40 counters. Use only portable checked tables and the G39 synthetic cases."""

import gzip
import io
import json
import runpy
import subprocess
import tempfile
import unittest
from collections import Counter
from itertools import product
from pathlib import Path
from types import SimpleNamespace

from tibo import ROOT
from tibo.quartet_rows import direction, distances, integers
from tibo.systematics import rows

HOME = ROOT / "study/g40/independent"
G = SimpleNamespace(**runpy.run_path(str(HOME / "grade.py")))
A = G.audit
CASE = json.loads((ROOT / "tests/fixtures/g39/cases.json").read_text())


class IndependentTests(unittest.TestCase):
    def test_median_against_explicit_quartets(self):
        left, right, c, d, extra = (CASE[k] for k in ("L", "R", "C", "D", "e"))
        anchors = left + right + c + d
        entries = CASE["trees"][:-1]
        lines = [f"{len(anchors)} " + " ".join(map(str, anchors)), "1"]
        for group in (left, right, c, extra):
            lines.append(f"{len(group)} " + " ".join(map(str, group)))
        lines.extend(f"{i} {tree}" for i, tree in enumerate(entries))
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "ledger"
            subprocess.run(
                ["c++", "-std=c++17", "-O3", str(HOME / "ledger.cpp"), "-o", str(exe)], check=True
            )
            data = io.BytesIO(
                subprocess.check_output([str(exe)], input=("\n".join(lines) + "\n").encode())
            )
        for i, text in enumerate(entries):
            self.assertEqual(data.readline(), (str(i) + "\n").encode())
            matrix = distances(integers(text.encode()))
            for q in ("O", "I"):
                for tip in extra:
                    zones = ([tip], left + right, c, d) if q == "O" else (left, right, [tip], c)
                    arms = [matrix.keys() & set(v) for v in zones]
                    votes = Counter(direction(matrix, *leaves) for leaves in product(*arms))
                    actual = A.CELL.unpack(data.read(A.CELL.size))
                    self.assertEqual(actual, (*map(len, arms), *(votes[k] for k in range(4))))
        self.assertFalse(data.read())

    def test_interval_tie_falls_back_to_fractions(self):
        data = b"".join(A.CELL.pack(*c) for c in CASE["rounding"])
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "score"
            G.compile_counter(exe)
            with subprocess.Popen([str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as job:
                checks = Counter()
                result = list(G.responses(job, data, 1, len(CASE["rounding"]), "O", checks))
                job.stdin.close()
                self.assertEqual(job.wait(), 0)
        self.assertGreater(checks["rational_fallback"], 0)
        self.assertEqual(result, [(3, "mixed", 2, "mixed", 1, "single")])

    def test_direction_does_not_pool(self):
        self.assertEqual(G.flags("O", "A", "A", "A"), 0)
        self.assertEqual(G.flags("O", "B", "C", "B"), 8)
        self.assertEqual(G.flags("I", "C", "C", "C"), 5)
        self.assertEqual(G.flags("I", "missing", "missing", "missing"), 0)
        self.assertEqual(G.flags("I", "B", "B", "B") | G.flags("O", "C", "C", "C"), 15)

    def test_summary_and_digests(self):
        stats = json.loads((HOME / "summary.json").read_text())
        self.assertEqual(stats["cells"], 118061648)
        self.assertEqual(sum(v["G39_matched"] for v in stats["panels"].values()), 117108)
        with (
            gzip.open(HOME / "ledger.tsv.gz", "rb") as f,
            gzip.open(HOME.parent / "counts/ledger.tsv.gz", "rb") as other,
        ):
            self.assertEqual(f.read(), other.read())
        reference = list(rows(ROOT / "study/g39/counts/ledger.tsv"))
        self.assertEqual(
            [r for r in rows(HOME / "ledger.tsv.gz") if r["node"] == A.FOCUS], reference
        )

    def test_final_decisions_and_blocks(self):
        for name, cols, n, expected in (
            ("profiles.tsv.gz", G.PROFILE, 4, 319462),
            ("blocks.tsv.gz", G.BLOCK, 3, 152733),
        ):
            self.assertEqual(
                G.compare(HOME / name, HOME.parent / "scores" / name, cols, n), expected
            )


if __name__ == "__main__":
    unittest.main()
