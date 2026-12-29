"""G43. Full topology catalog, missingness, weighting and empirical witnesses."""

import io
import json
import subprocess
import unittest
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from tibo import ROOT
from tibo.five_leaf import query
from tibo.five_leaf_counts import COUNTS, HOME, compiled, read_cell, validate
from tibo.five_leaf_scores import (
    EVENTS,
    RESULTS,
    WINDOWS,
    by_base,
    per_site,
    run,
    sign,
    windows,
)
from tibo.five_leaf_theory import THEORY, check_witness
from tibo.systematics import rows

FIX = json.loads((ROOT / "tests/fixtures/g43/trees.json").read_text())


class CounterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.exe = Path(temp.name) / "five"
        compiled(cls.exe)
        cls.arms = FIX["arms"]
        cls.extra = FIX["extra"]

    def evaluate(self, trees, valid=True):
        anchors = sorted(x for arm in self.arms for x in arm)
        plan = [f"7 {len(anchors)} 1 {len(trees)}", " ".join(map(str, anchors)), str(self.extra)]
        plan.extend(" ".join(map(str, [len(arm), *arm])) for arm in self.arms[:3])
        raw = ("\n".join(plan + trees) + "\n").encode()
        result = subprocess.run([str(self.exe)], input=raw, capture_output=True, check=False)
        if not valid:
            self.assertNotEqual(result.returncode, 0)
            return None
        self.assertEqual(result.returncode, 0, result.stderr)
        f = io.BytesIO(result.stdout)
        data = [read_cell(f, self.arms, self.extra) for _ in trees]
        self.assertEqual(f.read(), b"")
        return data

    def test_all_unrooted_trees(self):
        known = FIX["all"]
        self.assertEqual(set(known), set(THEORY))
        cases = self.evaluate(list(known.values()))
        for word, (cell, details) in zip(known, cases, strict=True):
            self.assertEqual(cell[:5], (1,) * 5)
            self.assertEqual(list(details), [word])
            self.assertEqual(details[word][0], 1)
        self.assertEqual(Counter(r["edges"] for r in THEORY.values()), {0: 1, 1: 10, 2: 15})
        self.assertEqual(len({w[:3] for w in known}), 23)
        self.assertEqual({w for w, f in EVENTS.items() if f["same_O_I"]}, {"CCCAB", "CCBAC"})
        for word, f in EVENTS.items():
            if word[-1] in "AU" and f["I"]:
                self.assertFalse(f["one_O"] or f["different_O"] or f["same_O"])

    def test_unbalanced_multiplicity(self):
        [(cell, details)] = self.evaluate([FIX["multi"]])
        self.assertEqual(cell[:5], (1, 2, 1, 1, 2))
        self.assertEqual(list(details), ["ABBBB"])
        n, tips, ds = details["ABBBB"]
        self.assertEqual((n, tips), (4, (1, 2, 3, 4, 5)))
        with self.assertRaises(ValueError):
            check_witness("CCCAB", tips, ds)
        with self.assertRaises(ValueError):
            validate(cell, {"ABBBB": n - 1, "AAAAA": 1})
        with self.assertRaises(ValueError):
            validate(cell, {"BBBAA": n})
        groups = [(sign(x), sign(y)) for _, x, y in windows(cell, {"ABBBB": n})]
        self.assertEqual(groups, [("B", "B"), ("B", "B"), ("mixed", "B"), ("missing", "missing")])

    def test_native_and_empty(self):
        data = self.evaluate(FIX["absent"])
        entries = [(i, str(i), c, m) for i, (c, m) in enumerate(data)]
        series, sites = per_site({}, entries)
        self.assertEqual(len(sites), len(WINDOWS) * len(data))
        self.assertEqual([k for k in series if series[k]], [("native", "O"), ("native", "I")])
        self.assertEqual(series["native", "O"], [(0, "0", (0, 0, 1, 0))])
        self.assertEqual(series["native", "I"], [(1, "1", (0, 0, 1, 0))])
        self.assertTrue(
            all(s["O"] == s["I"] == "missing" for s in sites if s["window"] != "native")
        )
        self.assertTrue(all(not r["loci"] and r["mean_same_O_I"] == "" for r in by_base(entries)))

    def test_invalid_input(self):
        for tree in FIX["invalid"]:
            self.evaluate([tree], False)


class Observations(unittest.TestCase):
    def test_scores_replay(self):
        run()
        summary = json.loads((RESULTS / "summary.json").read_text())
        self.assertEqual(summary["checked_profiles"], 48)
        self.assertEqual(summary["locus_rows"], 4 * 8472)
        for panel in summary["by_panel"].values():
            self.assertEqual([panel[w]["both_blocks"] for w in WINDOWS], [3, 2, 2, 0])
        independent = json.loads((HOME / "independent/summary.json").read_text())
        manifest = json.loads((COUNTS / "manifest.json").read_text())
        self.assertEqual(independent["sha256"], manifest["patterns.tsv.gz"]["sha256"])
        self.assertEqual((independent["rows"], independent["selections"]), (9461, 34020526))

    def test_witnesses_and_missing_data(self):
        r = query("tbm002004", locus="4471", pattern="CCCAB")
        self.assertEqual(r["raw_locus_count"], 9400)
        self.assertEqual(r["raw_witnesses"][0]["tip_D"], "152")
        self.assertEqual(query("tbm002004", locus="4471", pattern="CCBAC")["raw_locus_count"], 0)
        m = query("tbm002004", locus="4893", pattern="CCCAB", window="paired")
        self.assertEqual(m["site"]["O"], "missing")
        self.assertEqual(m["raw_margins"]["OL_C"], "7594")
        self.assertIsNone(m["raw_locus_count"])
        self.assertEqual(len(query("i10-n08415")["decisions"]), 4)
        for kwargs in (
            {"member": "i10-n08415", "locus": "4471"},
            {"member": "tbm002004", "locus": "-1"},
            {"member": "tbm000017", "pattern": "BBBBB"},
            {"member": "other"},
        ):
            with self.assertRaises(ValueError):
                query(**kwargs)

    def test_paired_counterexamples(self):
        linked = [r for r in query()["decisions"] if r["both_robust"] == "1"]
        self.assertEqual(
            [(r["paired"], r["both_reverse"], r["both_match"]) for r in linked],
            [("158", "37", "27"), ("72", "39", "35"), ("98", "64", "56")],
        )
        for r in rows(RESULTS / "strata.tsv.gz"):
            if r["base"] in ("A", "U"):
                self.assertTrue(
                    all(
                        int(r["tuples_" + k]) == 0 for k in ("same_O_I", "one_O_I", "different_O_I")
                    )
                )
