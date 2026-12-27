"""Regression tests that use only checked-in public study files."""

import gzip
import shutil
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

from tibo import ROOT
from tibo.ledger import Ledger
from tibo.study_files import INVENTORY, Resources, dimensions, fetch
from tibo.study_release import projection, stats
from tibo.study_validation import content


class LedgerChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.public = Ledger()

    def test_frozen_counts_and_refs(self):
        d = self.public.doc
        summary = stats(d)
        self.assertEqual((summary["objects"], summary["references"]), (54353, 225738))
        self.assertEqual(summary["tableRows"], 3374687)
        self.assertEqual(len(d["classifications"]), 82)
        self.assertEqual(sum(x["keepWorking"] for x in d["branchDecisions"]), 11735)
        self.assertEqual(sum(x["keepStrict"] for x in d["branchDecisions"]), 2753)
        self.assertEqual(sum(x["opponents"] for x in d["branchDecisions"]), 1064)
        self.assertEqual(sum(x["choices"] for x in d["quartetTransitions"]), 31008734433)

    def test_three_policies(self):
        d = self.public.query("kew4:k4-s04369")["registration"]
        ids = lambda p: {i["record"] for i in d[p]["records"]}
        self.assertEqual(ids("expanded"), {"tbm019281"})
        self.assertEqual(ids("scoped"), {"tbm019281", "tbm009489"})
        self.assertEqual(ids("previous"), ids("scoped"))
        self.assertEqual(d["previous"]["unit"], d["scoped"]["unit"])
        self.assertEqual(self.public.query("tbm009489", view="g33.working")["state"], "not_sampled")
        self.assertEqual(self.public.query("tbm009489", view="g33.whole.working")["state"], "displayed")
        with self.assertRaises(ValueError):
            self.public.query("nuclear:k4-s04369")

    def test_split_crossing_and_compatible(self):
        found = set()
        for r in self.public.doc["reidentifications"]:
            state = r["state"]
            if state in found:
                continue
            found.add(state)
            name = r["target"].split(".")[1] + "_" + r.get("model", "joint")
            answer = self.public.query(r["group"], view=name)
            if state == "exact":
                self.assertEqual(answer["state"], "displayed")
            else:
                observed = answer["reidentification"]
                self.assertEqual(observed["status"], "split_unit" if state == "split" else state)
                if state == "crossing":
                    self.assertEqual(r["opponent"], observed["branch"])
        self.assertEqual(found, {"split", "exact", "crossing", "compatible"})

    def test_not_tested_and_no_common_members(self):
        decision = self.public.query("i10-n40515")
        self.assertTrue(decision["branch"]["keepStrict"])
        self.assertEqual(decision["branch"]["decision"], "not_tested")
        self.assertEqual(decision["branch"]["extensions"][1]["status"], "none")
        self.assertTrue(decision["certificates"]["strict"])
        a = self.public.query("i10-n01423", view="g33.whole.strict", members=True)
        self.assertEqual(a["state"], "displayed")
        self.assertTrue(a["records"])
        self.assertEqual(self.public.query("i10-n00001")["state"], "root")

    def test_anchor_projections(self):
        for key in ("tbcbad", "tbc00000000000000000000"):
            with self.assertRaisesRegex(ValueError, "anchor set not described"):
                self.public.query(key, view="g33.whole.working")
        root = self.public.query("i10-n00001", view="g33.whole.strict", members=True)
        self.assertEqual(root["state"], "root")
        self.assertEqual(len(root["path"]), 1)
        self.assertEqual(root["terminals"], 22005)
        self.assertEqual(len(root["records"]), 30770)
        old = self.public.query("i10-n20653", view="g33.whole.working")
        self.assertEqual(old["state"], "not_displayed")
        self.assertEqual(old["anchorView"]["decision"], "counter")
        self.assertEqual(old["reason"], "anchor_not_displayed")
        self.assertEqual(old["historicalExtension"]["study"], "plan.g28")
        self.assertEqual(old["historicalExtension"]["status"], "one")
        no = self.public.query("i10-n40515", view="g33.whole.strict")
        self.assertEqual(no["reason"], "no_unique_extension")
        self.assertEqual(no["historicalExtension"]["status"], "none")

    def test_exact_transition(self):
        k = "g33-e951c44c1b2590d269b8"
        t = self.public.query(k, gene="5271", members=True)
        self.assertEqual(t["transition"]["claims"], ["decision.i10-n20653"])
        self.assertEqual(t["matched"]["row"]["xz_xy"], "15")
        self.assertEqual(t["change"]["row"]["switched"], "15")
        self.assertEqual(
            {r["zone"] for r in self.public.rows("g34.results.contexts") if r["test"] == k}, {"a", "b"}
        )
        for part in "xzyd":
            self.assertIn(t["firstWitness"]["records"][part], t["arms"][part])
        self.assertEqual(t["firstWitness"]["locus"], "5271")
        unseen = self.public.query(k, gene="4471")
        self.assertEqual(unseen["matched"]["row"]["z"], "0")
        self.assertEqual(unseen["firstWitness"], t["firstWitness"])
        self.assertNotIn("sampleRecords", unseen)
        with self.assertRaisesRegex(ValueError, "requires a G33"):
            self.public.query("i10-n00001", gene="5271")
        decision = self.public.query("i10-n20653", sources=True)
        self.assertFalse(decision["branch"]["keepWorking"])
        self.assertEqual(decision["branch"]["decision"], "counter")
        self.assertTrue({"lit16.k4", "lit16.k3"} <= {s["id"] for s in decision["sources"]})
        with self.assertRaises(ValueError):
            self.public.query("g34.inputs.matched", where=[k])
        with self.assertRaises(ValueError):
            self.public.query(k, gene="not-an-observation")

    def test_exact_keys_and_sources(self):
        for key in ("move.tbm009489", "move.g33-35e9a578ebc8ad4467dd"):
            with self.assertRaisesRegex(ValueError, "unknown transition"):
                self.public.query(key)
        k = "g33-e951c44c1b2590d269b8"
        for info in (
            self.public.query("move." + k, sources=True),
            self.public.query(k, gene="5271", sources=True),
            self.public.query("i10-n20653", sources=True),
            self.public.query("g34.inputs.matched", where=[k, "5271"], sources=True),
        ):
            self.assertTrue({"lit16.g33", "lit16.g34"} <= {x["id"] for x in info["sources"]})
        self.assertIn(
            "lit16.g27", {x["id"] for x in self.public.query("tbm009489", sources=True)["sources"]}
        )

    def test_same_tree_different_observation_universes(self):
        left, right = [
            self.public.histories(view, "marine", "all", "0", "1:1")[0]
            for view in ("g27_working", "g27_working_linked")
        ]
        self.assertEqual(left["optima"], right["optima"])
        self.assertEqual(len(left["optima"]), 2)
        self.assertEqual((left["sampling"]["coding"], right["sampling"]["coding"]), (301, 506))
        v = self.public.histories("onekp", "author_form", "all", "free", "ordered")
        self.assertEqual(v[0]["observations"], "no_observations")
        self.assertEqual({x["root"] for x in v[0]["optima"]}, set("0123"))

    def test_rehashing_does_not_change_the_external_release(self):
        changed = {**self.public.doc}
        changed["researchBundles"] = deepcopy(changed["researchBundles"])
        changed["studyPlans"] = deepcopy(changed["studyPlans"])
        bindings = changed["studyPlans"][-1]["bindings"]
        a, b = bindings[0], bindings[1]
        a["file"], b["file"] = b["file"], a["file"]
        changed["researchBundles"][0]["content"] = content(changed)
        with self.assertRaisesRegex(ValueError, "unexpected public research projection"):
            projection(changed)

    def test_resource_boundaries(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            (base / INVENTORY).parent.mkdir(parents=True)
            shutil.copyfile(ROOT / INVENTORY, base / INVENTORY)
            with self.assertRaisesRegex(ValueError, "missing research file"):
                Resources(base).describe("tel16.records")
            link = base / "study/alias"
            link.symlink_to(ROOT / "study/tel16", target_is_directory=True)
            with self.assertRaisesRegex(ValueError, "symbolic"):
                fetch(base, "study/alias/records.tsv.gz")
            for name in ("../outside", "study//file", "study/./data", "/absolute", r"a\b", "a:b"):
                with self.assertRaisesRegex(ValueError, "unsafe"):
                    fetch(base, name)
            p = base / "study/tel16/records.tsv.gz"
            shutil.copyfile(ROOT / "study/tel16/records.tsv.gz", p)
            files = Resources(base)
            files.load("tel16.records")
            # Reorder two real rows, preserving identities, header and counts.
            lines = gzip.decompress(p.read_bytes()).splitlines(keepends=True)
            lines[1], lines[2] = lines[2], lines[1]
            raw = b"".join(lines)
            p.write_bytes(gzip.compress(raw, mtime=0))
            with self.assertRaisesRegex(ValueError, "changed during read"):
                files.load("tel16.records")
            with self.assertRaisesRegex(ValueError, "duplicate compound key"):
                dimensions(raw + lines[1], ["record"], "tampered")
            with self.assertRaisesRegex(ValueError, "ambiguous header"):
                dimensions(raw.replace(b"sample\tstudy", b"sample\tsample", 1), ["record"], "tampered")
            (base / INVENTORY).write_bytes(
                (base / INVENTORY).read_bytes().replace(b"plan.g34", b"plan.g33")
            )
            with self.assertRaisesRegex(ValueError, "inventory changed"):
                Resources(base)


if __name__ == "__main__":
    unittest.main()
