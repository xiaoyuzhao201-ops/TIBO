"""Public numeric checks for G11 and the G23 membership crosswalk."""
from collections import Counter
from pathlib import Path
import unittest
from tibo.systematics import rows
from tools.g11_compare import assess, compare

BASE=Path(__file__).resolve().parents[1]/"study/g11"


class Conditions(unittest.TestCase):
    def setUp(self):
        self.row=next(r for r in rows(BASE/"measurements.tsv.gz") if all(assess(r)[0]))

    def test_neighbourhood_and_presence(self):
        self.assertTrue(assess(dict(self.row,ties="PW"))[0][0])
        self.assertFalse(assess(dict(self.row,ties="PW"))[0][1])
        self.assertFalse(assess(dict(self.row,ties="P-"))[0][0])
        self.assertFalse(assess(dict(self.row,endpoints="PPPPW"))[0][1])
        self.assertFalse(assess(dict(self.row,tenths="-FFFFFFFFF"))[0][0])

    def test_ties_and_root(self):
        self.assertFalse(assess(dict(self.row,broken="solution@40"))[0][2])
        for state in ("incomplete","weak","absent"):
            self.assertFalse(assess(dict(self.row,train1=state))[0][3])

    def test_negative_evidence(self):
        self.assertTrue(assess(dict(self.row,chen="ac",chen50="bc"))[0][4])
        self.assertTrue(assess(dict(self.row,chen="ac",chen50="sister"))[0][4])
        self.assertFalse(assess(dict(self.row,chen="bc",chen50="bc"))[0][4])
        self.assertFalse(assess(dict(self.row,tree_chen="conflict"))[0][5])
        self.assertNotIn("chen",assess(dict(self.row,chen="absent",chen50="absent"))[3])

    def test_all_memberships(self):
        summary=compare(BASE,None)
        self.assertEqual(summary["overlap"]["crossed31"]["locus_review"],24)
        self.assertEqual(summary["overlap"]["halves20"]["locus_review"],16)
        self.assertEqual(summary["heldout"]["all"]["increased"],187)
        self.assertLess(summary["heldout"]["all"]["equal"],0)

    def test_material_limits(self):
        with_support=[r for r in rows(BASE/"comparison.tsv") if r["prior_genetic"]=="1"
                      and r["g23"]=="supports"]
        ids={r["previous"] for r in with_support}
        tests=Counter((r["peer"],r["policy"]) for r in rows(BASE.parent/"g23/results/comparisons.tsv.gz")
                      if r["primary"]=="1" and r["node"] in ids)
        self.assertEqual(tests,{("nuclear","same_unit"):130,("nuclear","literal_runs"):101})
        group=[r for r in with_support if r["locus_review"]=="1" and r["g23_halves"]=="supports"]
        self.assertEqual([r["previous"] for r in group if not r["corroborating"]],["i10-n16075"])


if __name__=="__main__":
    unittest.main()
