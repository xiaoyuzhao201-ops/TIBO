import unittest

from tibo.orchid_comparison import HOME, assemble, deliver, rows


class OrchidComparisonTests(unittest.TestCase):
    def test_replay(self):
        deliver(HOME / "results", assemble(), True)
        changes = list(rows(HOME / "results/changes.tsv"))
        self.assertEqual(len(changes), 48)
        self.assertTrue(
            all(r["same"] == r["total"] and r["changed"] == "0" for r in changes)
        )

    def test_common(self):
        profiles = [
            r for r in rows(HOME / "results/profiles.tsv.gz") if r["window"] == "four"
        ]
        self.assertEqual(len(profiles), 32)
        self.assertEqual(
            {
                (r["node"], r["n"], r["I"], r["left"], r["right"], r["joint"])
                for r in profiles
            },
            {
                ("i10-n08258", "20", "", "", "C", ""),
                ("i10-n08415", "36", "C", "C", "C", ""),
            },
        )
        for r in rows(HOME / "results/conditions.tsv"):
            self.assertEqual(r["compatible"], "" if "tbm008561" in r["kept"] else "OO")
