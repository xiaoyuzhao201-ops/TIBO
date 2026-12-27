"""G36 matched versions, arity changes and counterfactual windows."""

import io
import json
import unittest
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from tibo import ROOT
from tibo.early import path, query
from tibo.early_counts import WORDS, constrained, tally
from tibo.early_kew import INPUTS, map_old, originals
from tibo.early_results import EXAMPLE, contrast, match, opposed
from tibo.grass_trees import Forks
from tibo.quartet_rows import direction, distances, integers, leaves
from tibo.systematics import rows
from tools.fetch_early_trees import obtain


class EarlyFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.case = json.loads((ROOT / "tests/fixtures/early36.json").read_text())

    def test_one_run_and_one_occurrence(self):
        roster = {
            f"ERR900{t}": (t, sha256(f"alpha_ERR900{t}".encode()).hexdigest()) for t in range(1, 7)
        }
        tree, n, changed = map_old(self.case["labels"].encode(), roster)
        self.assertEqual((leaves(tree), n, changed), ({1, 3}, 8, [3]))

    def test_reordered_arms_and_withdrawal(self):
        trees = [integers(t.encode()) for t in self.case["trees"]]
        models = list(map(Forks, trees))
        matrices = list(map(distances, trees))
        for base in range(4):
            roles = self.case["roles"][base:] + self.case["roles"][:base]
            masks = [sum(1 << i for i in s) for s in roles]
            for excluded in [set(), {5, 6}, {1, 7, 5}, {3}]:
                ref = Counter()
                after = Counter()
                for choice in product(*roles):
                    key = "".join(WORDS[direction(d, *choice)] for d in matrices)
                    self.assertEqual(key[1], "U")
                    ref[key] += 1
                    if excluded.isdisjoint(choice):
                        after[key] += 1
                _, actual, _, withdrawn = tally(masks, models, sum(1 << i for i in excluded))
                self.assertEqual((actual, withdrawn), (ref, after))
        self.assertEqual(tally([0, *masks[1:]], models)[1], {})

    def test_no_promotions_and_margin_limit(self):
        self.assertTrue(opposed("xy", "yz"))
        self.assertFalse(opposed("single", "xy"))
        self.assertEqual(contrast(True, False, 0), "missing")
        self.assertEqual(contrast(True, False, 1), "lost")
        self.assertEqual(match("yz", "xz", "xy"), "other")
        self.assertEqual(match("xy", "mixed", "xy"), "not_compared")
        self.assertEqual(match("mixed", "xz", "xy"), "undecided")
        with self.assertRaisesRegex(ValueError, "subtable"):
            constrained({"ABC": 2, "BBC": 3}, {"BC": 4}, 2, lambda x: x[1:])

    def test_check_before_install_and_resume(self):
        raw = self.case["trees"][0].encode()
        s = {
            "gene": "9000",
            "release": "demo",
            "bytes": len(raw),
            "sha256": sha256(raw).hexdigest(),
            "url": "https://example.invalid/numerical.tree",
        }

        def open_fake(request, timeout):
            f = io.BytesIO(raw)
            f.url = request.full_url
            return f

        with TemporaryDirectory() as loc:
            folder = Path(loc)
            self.assertRaises(ValueError, obtain, folder, s, offline=True)
            self.assertRaises(ValueError, obtain, folder, {**s, "bytes": 1}, fetch=open_fake)
            self.assertEqual(list(folder.iterdir()), [])
            self.assertEqual(obtain(folder, s, fetch=open_fake), 1)
            self.assertEqual(obtain(folder, s, offline=True), 0)
            f = next(folder.iterdir())
            f.write_bytes(raw[::-1])
            self.assertRaises(ValueError, obtain, folder, s, fetch=open_fake)
            self.assertEqual(f.read_bytes(), raw[::-1])


class EarlyStudy(unittest.TestCase):
    def test_file_vs_projection(self):
        self.assertEqual(len(originals()), 698)
        meta = list(rows(INPUTS / "ledger.tsv.gz"))
        self.assertEqual(sum(int(r["missing_file"]) for r in meta), 8)
        self.assertEqual(
            [
                (r["version"], r["gene"], r["original_tips"])
                for r in meta
                if r["used"] == "0" and r["missing_file"] == "0"
            ],
            [("1.1", "6514", "619")],
        )

    def test_comparison(self):
        data = query()["results"]
        self.assertEqual(data["234"]["old_by_status"], {"missing": 2, "lost": 3, "retained": 20})
        self.assertEqual(data["234"]["early"]["2.1"], {"3.0": 9, "undecided": 11})
        for mode, xz in [("234x", 35), ("1234x", 2)]:
            d = data[mode]["withdrawal_changed_tests"]
            self.assertEqual((d["xz_changed"], d["vote_changed"], d["half_changed"]), (xz, 0, 0))

    def test_scope_does_not_transfer(self):
        result = query("i10-n20653")
        self.assertEqual(
            [(r["mode"], r["usable"], r["status"]) for r in result["comparison"][:3]],
            [("134", "4", "retained"), ("234", "5", "lost"), ("1234", "3", "lost")],
        )
        self.assertEqual(
            [r["vote"] for r in result["profiles"] if r["mode"] == "1234"],
            ["mixed", "xy", "mixed", "mixed"],
        )
        self.assertEqual(len(list(rows(path("example")))), 45)
        for style in ("ordered", "unordered"):
            data = [r for r in rows(path("reuse")) if r["identity"] == style and r["mode"] == "1234"]
            self.assertEqual(sum(int(r["n"]) for r in data), 566119)
            self.assertEqual(sum(int(r["n"]) * len(r["tests"].split(",")) for r in data), 844947)

    def test_direct(self):
        r = query(EXAMPLE, "1234", "5271", [6800, 6798, 6794, 6791])
        self.assertEqual(r["joint"]["counts"], "BBBA:15")
        self.assertEqual(r["witness"]["word"], "BBBA")
        self.assertRaisesRegex(
            ValueError, "quartet not in", query, EXAMPLE, "1234", "5271", [6800, 6794, 6798, 6791]
        )
        self.assertRaisesRegex(ValueError, "unknown G36", query, "unknown")
        self.assertRaisesRegex(ValueError, "one test", query, EXAMPLE, "1234", "absent")
