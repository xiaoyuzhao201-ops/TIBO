"""Enumerate every mask and clade pair on small shared and unequal sets."""
from itertools import combinations,product
import unittest
from tests.test_common_exhaustive import families,source,restrict
from tibo.systematics.masking import audit,least


def solve(a,b):
    labels=sorted(max(a,key=len)&max(b,key=len))
    for n in range(len(labels)+1):
        answers=set()
        for mask in combinations(labels,n):
            keep=set(labels)-set(mask)
            x=restrict(a,keep)
            y=restrict(b,keep)
            if all(not s&t or s<=t or t<=s for s in x for t in y):
                answers.add(frozenset(mask))
        if answers:
            return answers


class Masking(unittest.TestCase):
    def test_all_four(self):
        for left,right in (("abcd","abcd"),("abcd","bcde")):
            for a,b in product(families(tuple(left)),families(tuple(right))):
                expected=solve(a,b)
                report,parts,_,options,_=audit(source(a),source(b))
                choices=[[v["masked"].split(",") for v in options if v["component"]==r["component"]]
                         for r in parts]
                actual={frozenset(x for part in pick for x in part) for pick in product(*choices)}
                self.assertEqual(actual,expected)
                self.assertEqual(report["alternatives"],len(actual))
                self.assertEqual(report["minimum"],len(next(iter(actual))))

    def test_cover_whole_cells(self):
        self.assertEqual(least([[{"a","b"},{"c","d"},{"e","f"}],[{"a"},{"b"},{"e","f"}]]),
                         [("a","b"),("e","f")])
        with self.assertRaises(ValueError):
            least([[{"x"},{"x","y"},{"z"}]])
        self.assertEqual(least([]),[()])
