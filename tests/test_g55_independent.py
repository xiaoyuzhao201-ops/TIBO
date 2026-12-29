"""G55. Background complement, raw adverse cases, equality at half and historical scope."""

import unittest
from collections import Counter

from study.g50.independent.count import rows
from study.g55.independent import count, grade
from study.g55.independent.focus import AUDIT, history
from study.g55.independent.witness import CASES, issues


class BackgroundTests(unittest.TestCase):
    def test_archived_comparisons(self):
        count.run()
        grade.run()
        g50 = count.HERE.parents[1] / "g50/independent/ledger.tsv.gz"
        seen = {r["node"] for r in rows(g50)}
        extra = {r["node"] for r in rows(count.HERE / "ledger.tsv.gz")}
        self.assertFalse(seen & extra)
        self.assertEqual(len(seen | extra), 20473)

    def test_alternate_and_split(self):
        b = (7, "B", 3, "B", 4, "B")
        a = (7, "A", 3, "A", 4, "A")
        c = (7, "C", 3, "C", 4, "mixed")
        self.assertEqual(grade.decision("R", b, b, True)[0], "conflict")
        self.assertEqual(grade.decision("R", c, a, True)[0], "idle")
        self.assertEqual(grade.decision("R", c, a, False)[0], "opposite")
        self.assertEqual(grade.decision("D", a, b, True)[0], "opposite")

    def test_scope_and_legacy_gate(self):
        self.assertEqual(sum(map(len, issues().values())), 663)
        history_rows = list(rows(AUDIT / "history.tsv.gz"))
        self.assertEqual(history_rows, history())
        stages = Counter(
            (r["g10_gate"] == "candidate", r["g23_working"], r["g31_N_working"])
            for r in history_rows
            if r["working"] == "0"
        )
        self.assertEqual(
            stages, {(False, "0", "0"): 167, (True, "0", "0"): 66, (True, "1", "0"): 9}
        )

    def test_exact_half_and_matching_markers(self):
        same = {r["position"]: r for r in rows(AUDIT / "markers.tsv.gz")}
        self.assertEqual(len(same), 25)
        for r in rows(CASES / "markers.tsv.gz"):
            if r["case"] != "204" or r["position"] not in same:
                continue
            audit = same.pop(r["position"])
            self.assertEqual(r["locus"], audit["locus"])
            for q in ("O", "I"):
                for k in "ABCU":
                    self.assertEqual(audit[q + k], r[q.lower() + k])
        self.assertFalse(same)
        scores = {(r["group"], r["subset"]): r for r in rows(AUDIT / "scores.tsv.gz")}
        self.assertEqual(scores["I", "all"]["min_A"], "0.5")
        self.assertEqual(scores["I", "all"]["vote"], "mixed")
        self.assertEqual(scores["O", "all"]["vote"], "C")
        self.assertEqual(scores["O", "odd"]["vote"], "mixed")


if __name__ == "__main__":
    unittest.main()
