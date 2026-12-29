"""G72/G75. Joint deletions, zero coverage and exact switching thresholds."""

import json
import shutil
import subprocess
import tempfile
import unittest
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from tibo import ROOT
from tibo.boundary_counts import CELL, compile_counter
from tibo.boundary_scores import classify
from tibo.clade_effects import combine, grade
from tibo.clade_matched import RESULTS as MATCHED
from tibo.clade_matched import change_minimum, compute
from tibo.clade_paths import CODE, HOME, compile_worker
from tibo.clade_witness import mode
from tibo.early_decisions import source
from tibo.reference_paths import response
from tibo.systematics import rows

FIXTURE = json.loads((ROOT / "tests/fixtures/g75/switches.json").read_text())


def brute(x, y, scale, restore):
    for n in range(len(x) + 1):
        for selection in combinations(range(len(x)), n):
            scores = [
                b if j in selection else a
                for j, (a, b) in enumerate(zip(x, y, strict=True))
            ]
            if (2 * (sum(scores) - max(scores)) > (len(x) - 1) * scale) == restore:
                return n
    return None


class SwitchBound(unittest.TestCase):
    def test_all_two_to_four_marker_inputs(self):
        case = FIXTURE
        for n in case["lengths"]:
            for x in product(case["values"], repeat=n):
                for y in product(case["values"], repeat=n):
                    for restore in (False, True):
                        got = change_minimum(x, y, case["scale"], restore)
                        self.assertEqual(
                            None if got is None else len(got),
                            brute(x, y, case["scale"], restore),
                        )

    def test_reconstruct_and_compare(self):
        for name, data in compute().items():
            self.assertEqual(source(MATCHED, name).read_text(), data)
        r = next(
            r for r in rows(source(MATCHED, "cases.tsv")) if r["record"] == "tbm008466"
        )
        self.assertEqual(
            (r["n"], r["paired"], r["break_n"], r["restore_n"]),
            ("329", "329", "39", "6"),
        )
        self.assertEqual(
            sum(int(r["paired_pass"]) for r in rows(source(MATCHED, "cases.tsv"))), 10
        )

    def test_whole_majority_insufficient(self):
        a = FIXTURE["whole_passes_one_half_fails"]
        self.assertGreater(2 * (sum(a) - max(a)), (len(a) - 1) * FIXTURE["scale"])
        b = a[1::2]
        self.assertEqual(2 * (sum(b) - max(b)), (len(b) - 1) * FIXTURE["scale"])


class CladeProfiles(unittest.TestCase):
    def test_certificates(self):
        rows_ = list(rows(source(HOME / "scores", "coverage.tsv")))
        for r in rows_:
            self.assertEqual(
                sum(
                    int(r[k])
                    for k in ("certified", "disjoint", "entire", "traced", "unmeasured")
                ),
                int(r["profiles"]) * int(r["multi"]),
            )
        self.assertEqual(sum(int(r["changes"]) for r in rows_), 341059)
        self.assertEqual(sum(int(r["exact"]) for r in rows_), 106)

    def test_roles_and_missingness(self):
        info = next(rows(source(HOME / "witness", "votes.tsv.gz")))
        self.assertGreater(grade(info)[0], 0)
        with self.assertRaises(ValueError):
            grade(dict(info, n="0", n0="0", n1="0"))
        with self.assertRaises(ValueError):
            mode((0, 1, 2), grade(info))
        self.assertEqual(
            mode((1, 1, 1), (0, "missing", 0, "missing", 0, "missing")),
            "no_joint_marker",
        )

    def test_mix_sources_before_merging(self):
        base = next(rows(source(HOME / "scores", "clades.tsv.gz")))
        candidates = next(rows(source(HOME / "effects", "blocks.tsv.gz")))
        k = tuple(candidates[name] for name in ("node", "block", "question"))
        mapping = {(p, base[p]): [k] for p in ("z24-loci", "onekp-loci")}
        self.assertEqual(list(combine(base, {k: 1}, mapping)), [(*k, 1, 2)])
        self.assertEqual(list(combine(base, {k: 3}, mapping)), [(*k, 3, 0)])

    def test_outcomes(self):
        data = list(rows(source(HOME / "results", "groups.tsv")))
        census = Counter((r["layer"], r["prior"], r["same"]) for r in data)
        self.assertEqual(
            (census["strict", "1", "1"], census["working", "1", "1"]), (24, 19)
        )
        examples = list(rows(source(HOME / "witness", "states.tsv.gz")))
        self.assertEqual(len(examples), 295)
        self.assertEqual(
            {(r["layer"], r["hard"]) for r in examples},
            {("strict", "1"), ("working", "0")},
        )
        self.assertEqual(sum(r["coverage"] == "measured" for r in examples), 18)


@unittest.skipUnless(shutil.which("c++"), "C++ compiler not available")
class CompoundWorker(unittest.TestCase):
    def test_original_quartet_counter(self):
        cfg = FIXTURE["joint"]
        refs = cfg["references"]
        targets = cfg["plans"]
        a, b, c = cfg["arms"]
        count = len(cfg["trees"])

        def line(tips):
            return " ".join(map(str, [len(tips), *tips])) + "\n"

        def direct(exe, missing):
            def subset(tips):
                return [item for item in tips if item not in missing]

            body = (
                f"8 {count} 1\n" + line(subset(refs)) + "\n".join(cfg["trees"]) + "\n"
            )
            body += "".join(line(subset(k)) for k in (a, b, c)) + line([cfg["focus"]])
            raw = subprocess.check_output([str(exe)], input=body.encode())
            data = []
            for i in (0, 1):
                block = raw[count * CELL.size * i : count * CELL.size * (i + 1)]
                profile = classify(
                    [
                        (j, sum(v[4:]), *v[4:7])
                        for j, v in enumerate(CELL.iter_unpack(block))
                        if sum(v[4:])
                    ]
                )
                data.append((block, profile))
            return data

        with tempfile.TemporaryDirectory() as tmp:
            old, worker = (Path(tmp) / k for k in ("old", "new"))
            compile_counter(old)
            compile_worker(worker)
            baseline = direct(old, ())
            expected = {i: direct(old, q) for i, q in enumerate(targets, 1)}
            raw = (
                f"8 {count}\n"
                + line(refs)
                + "\n".join(cfg["trees"])
                + "\n"
                + str(len(targets))
                + "\n"
            )
            raw += "".join(str(i) + " " + line(q) for i, q in enumerate(targets, 1))
            buffer = bytearray(raw.encode())
            for j, sides in enumerate(((a + b, c), (c, a, b))):
                block, init = baseline[j]
                header = f"1 {j}\n" + "".join(line(s) for s in sides)
                code = "".join(CODE[x] for x in init[1::2])
                buffer.extend(
                    f"{header}{cfg['focus']} {init[0]} {init[2]} {code}\n".encode()
                    + block
                )
            text = subprocess.check_output(
                [str(worker)], input=bytes(buffer) + b"0\n"
            ).decode()
            outer, inner, totals = text.split("end\n")
            for j, part in enumerate((outer, inner)):
                actual = {}
                for s in part.splitlines():
                    _, idx, val = s.split(" ", 2)
                    actual[int(idx)] = response(val)[0]
                for i, q in expected.items():
                    self.assertEqual(actual.get(i, baseline[j][1]), q[j][1])
            self.assertEqual(sum(map(int, totals.split()[:5])), 2 * len(targets))
