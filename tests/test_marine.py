"""Unpruned four-state enumeration independent of the transition recurrences."""
from fractions import Fraction
from itertools import product
import unittest
from tests.test_common_exhaustive import Oracle,families,source
from tibo.marine import Histories,kinds,binary_regimes
from tibo.systematics.common import Profile


def signatures(family,obs,ordered):
    crown=max(family,key=len)
    parents=[(min((p for p in family if v<p),key=len),v) for v in family if v!=crown]
    fixed={frozenset([k]):s for k,s in obs.items()}
    free=family-fixed.keys()
    costs=[None]*4
    paths=[set() for _ in range(4)]
    for assignment in product(range(4),repeat=len(free)):
        data={**fixed,**dict(zip(free,assignment))}
        changes=[(data[p],data[v]) for p,v in parents if data[p]!=data[v]]
        cost=sum(abs(x-y) for x,y in changes) if ordered else len(changes)
        s=data[crown]
        if costs[s] is None or cost<costs[s]:
            costs[s]=cost
            paths[s].clear()
        if cost==costs[s]:
            paths[s].add(tuple(changes.count((x,3)) for x in range(3))+(sum(x==3 for x,y in changes),))
    return tuple((c,tuple(sorted(vs))) for c,vs in zip(costs,paths))


class LifeForms(unittest.TestCase):
    def test_bifurcating_and_partial(self):
        oracle=Oracle("abcd")
        star=min(oracle.all,key=len)
        for inputs in ([star],[families(tuple("abc"))[-1],families(tuple("bcd"))[-1]],
                       [families(tuple("abd"))[1],star]):
            profile=Profile({str(i):source(t) for i,t in enumerate(inputs)})
            viable=[oracle.all[i] for i in oracle.solutions(inputs) if len(oracle.all[i])==7]
            if not viable:
                continue
            solver=Histories(profile)
            for obs in [dict(a=0,b=3,c=2,d=1),dict(b=3,c=0),dict(b=1,d=3,c=2),
                        dict(a=2,c=0,d=1),dict(b=2,c=0),dict(a=1,b=1,d=2)]:
                for ordered in (True,False):
                    self.assertEqual(solver.solve(obs,ordered),{signatures(t,obs,ordered) for t in viable})

    def test_missing_tips_keep_intermediate_paths(self):
        profile=Profile({"t":source(min(families(tuple("abc")),key=len))})
        solver=Histories(profile)
        a=kinds(solver.solve({"a":3},ordered=False),0)
        b=kinds(solver.solve({"a":3},ordered=True),0)
        self.assertEqual(a,[(1,((0,((1,0,0,0),)),))])
        self.assertEqual({v for _,group in b for _,values in group for v in values},
                         {(1,0,0,0),(0,1,0,0),(0,0,1,0)})
        self.assertEqual(kinds(solver.solve({}),0),[(0,((0,((0,0,0,0),)),))])

    def test_cost_ratio_ties_and_root_choices(self):
        a=(((2,2),(4,0)),((0,5),))
        rows=list(binary_regimes([a],0))
        self.assertEqual([r[:3] for r in rows],[("interval","0","1"),("tie","1","1"),
                                                  ("interval","1","infinity")])
        self.assertEqual(rows[1][-1],(((0,),((2,2),(4,0))),))
        self.assertEqual([Fraction(lo) for kind,lo,_,_ in binary_regimes([a],None) if kind=="tie"],
                         [1,Fraction(3,2)])

    def test_invalid_state_or_excessive_branching(self):
        p=Profile({"x":source(min(families(tuple("abcd")),key=len))})
        with self.assertRaises(ValueError):
            Histories(p).solve({"d":4})
        with self.assertRaises(ValueError):
            Histories(p,limit=1).solve({"d":0})
