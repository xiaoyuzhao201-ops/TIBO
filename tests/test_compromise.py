"""Exact integer comparisons of mixed-source objectives."""
from fractions import Fraction
from itertools import permutations
import unittest

from tibo.systematics.compromise import cone, dot, skyline, winners
from tibo.systematics.score_review import study_weights


class WeightFaces(unittest.TestCase):
    def test_collinear_including_negative_scores(self):
        data=[(0,-9),(-4,-5),(-5,-4),(-9,0),(-5,-5),(-5,-4)]
        expected=data[:4]
        self.assertEqual(skyline(data),expected)
        table=winners(expected)
        for v in expected[1:3]:
            self.assertEqual(table[v],((1,1),((1,1),)))

    def test_single_point_strictly_inside(self):
        for order in permutations([(0,0,3),(0,3,0),(3,0,0)]):
            witness,region=cone((1,1,1),order)
            self.assertEqual((witness,region),((1,1,1),((1,1,1),)))

    def test_nondominated_but_unsupported(self):
        n=2**125
        sample=[(0,0,n),(0,n,0),(n,0,0),(1,1,1),(1,0,0),(0,0,0)]
        front=skyline(sample)
        self.assertEqual(set(front),set(sample[:4]))
        self.assertEqual(winners(front)[(1,1,1)],((),()))
        for v,(w,_) in winners(front).items():
            if w:
                self.assertTrue(min(w)>0 and all(dot(v,w)>=dot(p,w) for p in sample))

    def test_support_only_at_zero_is_excluded(self):
        self.assertEqual(cone((1,0),[(1,1)]),((),((1,0),)))
        self.assertEqual(skyline([(-1,),(-3,),(0,)]),[(0,)])

    def test_no_double_counting(self):
        self.assertEqual(study_weights("chen,z24","1/3,2.5")[1],
                         dict(chen=Fraction(1,3),z24=Fraction(5,2)))
        for args in [(None,"3"),("z24,z24raw",None),("onekp,onekp",None),("chen50","0"),
                     ("onekp","3/0"),("z24,chen","2"),("kew4","1"),("chen","nan")]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                study_weights(*args)
