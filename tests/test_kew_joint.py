"""G34. Synthetic brute-force checks of joint counts and sharp marginal bounds."""

import itertools
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from tibo.kew_shifts import query
from tibo.kew_transitions import COLUMNS, movements
from tibo.quartet_rows import direction, distances, integers
from tools.kew_joint import calculate, compile_worker

FIX = json.loads((Path(__file__).parent / "fixtures/kew34.json").read_bytes())


class JointCount(unittest.TestCase):
    def test_sharp_bounds(self):
        # Exhaust all non-negative integer 4x4 matrices with up to four draws.
        for size in range(5):
            best = {}
            for shape in itertools.combinations_with_replacement(range(16), size):
                q = [shape.count(i) for i in range(16)]
                margins = tuple(sorted(v // 4 for v in shape)), tuple(sorted(v % 4 for v in shape))
                total = sum(i // 4 != i % 4 for i in shape)
                switched = sum(i // 4 != i % 4 and i // 4 < 3 and i % 4 < 3 for i in shape)
                m = movements(q)
                self.assertEqual((m["switched"], m["to_u"] + m["from_u"]), (switched, total - switched))
                row = best.get(margins, (size, size, None, None))
                best[margins] = (
                    min(total, row[0]),
                    min(switched, row[1]),
                    m["min_changes"],
                    m["min_switched"],
                )
            for a, b, c, d in best.values():
                self.assertEqual((a, b), (c, d))

    @unittest.skipUnless(shutil.which("c++"), "needs C++17")
    def test_intersections(self):
        plans = {
            j: dict(zip(COLUMNS, p, strict=True))
            for j, p in enumerate(itertools.permutations(FIX["arms"]))
        }
        # Include ties for largest group, singleton colours, and missing arms.
        plans[24] = dict(zip(COLUMNS, ([1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]), strict=True))
        plans[25] = dict(zip(COLUMNS, ([1], [2], [3], [4]), strict=True))
        data = [(str(i), x.encode(), y.encode()) for i, (x, y) in enumerate(FIX["trees"])]
        with tempfile.TemporaryDirectory() as td:
            exe = Path(td) / "count"
            out = Path(td) / "raw"
            compile_worker(exe)
            calculate(exe, out, data, plans, {k: k for k in range(1, 13)})
            vals = iter(out.read_text().splitlines())
            seen = set()
            for i, (_, a, b) in enumerate(data):
                d1, d2 = distances(integers(a)), distances(integers(b))
                common = d1.keys() & d2.keys()
                for j, arms in plans.items():
                    pair = [sorted(common.intersection(arms[c])) for c in COLUMNS]
                    observed = [0] * 16
                    first = [0, 0, 0, 0, -1, -1]
                    for q in itertools.product(*pair):
                        x = direction(d1, *q)
                        y = direction(d2, *q)
                        observed[4 * x + y] += 1
                        if j not in seen and x != y and max(x, y) < 3:
                            seen.add(j)
                            first = [*q, x, y]
                    self.assertEqual(
                        list(map(int, next(vals).split())), [i, j, *map(len, pair), *observed, *first]
                    )
            self.assertIsNone(next(vals, None))

    def test_observed_example(self):
        example = query("g33-e951c44c1b2590d269b8", "5271")
        self.assertEqual(example["locus"]["transitions"][0][1], 15)
        self.assertEqual(example["locus"]["sizes"], [15, 1, 1, 1])
        self.assertEqual(example["summary"]["switched_count"], "61")
        self.assertEqual(example["summary"]["actual_robust"], "1")
        with self.assertRaises(ValueError):
            query("other")
