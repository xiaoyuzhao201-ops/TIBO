import gzip
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from unittest import TestCase

from tibo.marine_donor_rates import HOME, matches, rows, spans


class DonorRates(TestCase):
    def test_windows(self):
        root = HOME / "results"
        for key, digest in json.loads((root / "manifest.json").read_text()).items():
            data = (root / key).read_bytes()
            self.assertEqual(
                sha256(gzip.decompress(data) if key.endswith(".gz") else data).hexdigest(), digest
            )
        groups = defaultdict(list)
        for r in rows(root / "windows.tsv.gz"):
            groups[r["policy"], r["case"], r["root"]].append(
                {
                    k: int(v) if k.startswith(("allows_", "only_")) or k == "trees" else v
                    for k, v in r.items()
                }
            )
        self.assertEqual(len(groups), 27)
        self.assertEqual(sum(map(len, groups.values())), 1733)
        for r in rows(root / "summary.tsv"):
            data = groups[r["policy"], r["case"], r["root"]]
            for field in ("allows_0", "allows_1", "allows_2", "only_2"):
                self.assertEqual(r["all_" + field], spans(data, field, True))
                self.assertEqual(r["some_" + field], spans(data, field, False))
        for r in rows(root / "joint.tsv"):
            sections = [groups[r["policy"], r["case"], x] for x in ["0", "1", "free"]]
            for field in ["only_2", "allows_2"]:
                self.assertEqual(r[field], matches(sections, field))

    def test_conditional_root(self):
        data = list(rows(HOME / "results/windows.tsv.gz"))
        for policy in ("native", "no_same_name", "direct"):
            q = Fraction(5, 2) if policy == "direct" else Fraction(3)
            for key in ("base", "both"):
                (v,) = [
                    r
                    for r in data
                    if r["case"] == key
                    and r["policy"] == policy
                    and r["root"] == "1"
                    and (
                        r["lo"] == r["hi"] == str(q)
                        or Fraction(r["lo"]) < q
                        and (r["hi"] == "inf" or q < Fraction(r["hi"]))
                    )
                ]
                missing = 1 - Fraction(int(v["allows_2"]), int(v["trees"]))
                self.assertEqual(
                    missing,
                    0
                    if key == "base"
                    else Fraction(1488034509018020071072422016, 58306153827489675268439862045),
                )
