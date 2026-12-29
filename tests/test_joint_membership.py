import unittest
from collections import Counter

from tibo.benchmark import deliver
from tibo.joint_membership import HOME, assemble
from tibo.systematics import rows


class JointMembershipTests(unittest.TestCase):
    def test_replay(self):
        deliver(HOME / "results", assemble(), True)
        (s,) = rows(HOME / "results/summary.tsv")
        self.assertEqual(
            (int(s["joint"]), int(s["naive"]), s["prior"]), (28**4, 16**27, "1")
        )
        self.assertEqual(
            (int(s["implications"]), int(s["incompatible"])), (52 * 4, 299 * 4)
        )
        self.assertEqual(
            Counter(
                r["block"] for r in rows(HOME / "results/patterns.tsv")
            ).most_common()[0][1],
            28,
        )

    def test_extensions(self):
        counts = {
            (r["node"], int(r["mask"])): int(r["count"])
            for r in rows(HOME / "results/nodes.tsv")
        }
        pairs = list(rows(HOME / "results/pairs.tsv.gz"))
        self.assertEqual(len(pairs), 351)
        for pair in pairs:
            vec = list(map(int, pair["counts"].split(",")))
            self.assertEqual(sum(x > 0 for x in vec), 81)
            self.assertEqual(sum(vec), 28**4)
            for i in range(16):
                self.assertEqual(
                    sum(vec[16 * i : 16 * (i + 1)]), counts[pair["node"], i]
                )
                self.assertEqual(sum(vec[i::16]), counts[pair["other"], i])
        self.assertEqual(counts["i10-n00037", 0], 1)
        self.assertEqual(counts["i10-n00037", 15], 27**4)
