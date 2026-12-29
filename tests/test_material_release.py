import unittest
from collections import Counter

from tibo.early_decisions import source
from tibo.material_release_inputs import HOME, STUDY, minimal
from tibo.systematics import rows


class MaterialReleaseTests(unittest.TestCase):
    def test_necessary_records(self):
        refs = {r["term"]: r for r in rows(source(HOME / "results", "sources.tsv.gz"))}
        pairs = [
            (r["first"], r["second"])
            for r in rows(source(STUDY / "g56/results", "edges.tsv"))
            if r["layer"] == "working"
        ]
        self.assertEqual(len(pairs), 50)
        self.assertEqual(len(refs), 47356)
        for kind in ("record", "unit"):

            def origins(t, kind=kind):
                return frozenset(refs[t][kind + "s"].split(","))

            forced = {m for a, b in pairs for m in origins(a) & origins(b)}
            choices = minimal((origins(a), origins(b)) for a, b in pairs)
            self.assertEqual(len(forced), 6)
            self.assertEqual(choices, [forced])
            self.assertTrue(
                all(origins(a) <= forced or origins(b) <= forced for a, b in pairs)
            )
        involved = {
            r["term"]
            for r in refs.values()
            if len(r["records"].split(",")) > len(r["units"].split(","))
        }
        self.assertEqual(len(involved), 215)
        self.assertTrue(involved.isdisjoint({v for pair in pairs for v in pair}))

    def test_minimum_impact(self):
        cases = list(rows(source(HOME / "results", "options.tsv.gz")))
        self.assertEqual(
            Counter(c["kind"] for c in cases), {"demand": 96, "record": 1, "unit": 1}
        )
        self.assertEqual(sum(bool(c["six"]) for c in cases), 8)
        a, b, c = (r for r in cases if r["least"] == "1")
        self.assertEqual(
            (a["cost"], a["unique"], b["cost"], b["unique"]), ("7", "6456", "6", "6429")
        )
        self.assertEqual(b["dropped"], c["dropped"])
        self.assertEqual(len(b["dropped"].split(",")), 1262)
        self.assertEqual(b["off_graph"], "1222")
        changes = list(rows(source(HOME / "results", "changes.tsv.gz")))
        self.assertEqual(
            sum(r["prior_sets"] == "1" and r["kind"] == "record" for r in changes), 27
        )
        tally = Counter()
        for r in rows(source(HOME / "results", "variables.tsv.gz")):
            for field in ("yes", "no"):
                self.assertEqual(r["record_min_" + field], r["unit_min_" + field])
                tally[field] += int(r["demand_min_" + field]) - int(
                    r["unit_min_" + field]
                )
        self.assertEqual(tally, {"yes": 21, "no": 2343})


if __name__ == "__main__":
    unittest.main()
