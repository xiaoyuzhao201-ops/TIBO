"""A brute oracle: all binary completions, and every two-colouring within each."""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
import unittest
from tibo import ROOT
from tibo.refinement import infer,ways
from tibo.notation import encode,decode,read_document
from tibo.research import upgrade
from tibo.validate import validate
from tests.test_common_exhaustive import families,source


def oracle(labels,fixed,observed,roots,cost):
    outcomes=Counter()
    nodes=defaultdict(set)
    for family in families(labels):
        if len(family)!=2*len(labels)-1 or not fixed<=family:
            continue
        tree=source(family)
        free=sorted(set(tree.pre)-set(observed))
        best=None
        optima=[]
        for values in product((0,1),repeat=len(free)):
            assign={**observed,**dict(zip(free,values))}
            if assign[tree.root] not in roots:
                continue
            direction=[assign[k]-assign[p] for k,p in tree.parent.items() if p]
            g,l=direction.count(1),direction.count(-1)
            price=g*cost[0][1]+l*cost[1][0]
            if best is None or price<best:
                optima=[]
                best=price
            if price==best:
                optima.append((g,l,assign))
        outcomes[best,frozenset((g,l) for g,l,_ in optima),frozenset(a[tree.root] for _,_,a in optima)]+=1
        for _,_,assignment in optima:
            for k,v in assignment.items():
                nodes[k].add(v)
    return outcomes,nodes


class Resolutions(unittest.TestCase):
    def test_colouring_oracle(self):
        choices=[((0,1),(1,0)),((0,2),(1,0)),((0,1),(3,0))]
        for text,other in (("abcd",()),("abcde",("abc",)),("abcde",("ab","cd"))):
            labels=tuple(text)
            constraints=frozenset(frozenset(x) for x in (*labels,text,*other))
            tree=source(constraints)
            for i,code in enumerate(product((0,1,None),repeat=len(text))):
                if len(text)>4 and i%11:
                    continue
                obs={s:x for s,x in zip(labels,code) if x is not None}
                cost=choices[i%3]
                roots=[(0,),(1,),(0,1)][(i//3)%3]
                got=infer(tree.children,tree.root,obs,cost,roots)
                expected,nodes=oracle(labels,constraints,obs,roots,cost)
                found={(r["cost"],frozenset(map(tuple,r["gains_losses"])),frozenset(r["root_states"])):int(r["topologies"])
                       for r in got["classes"]}
                self.assertEqual(dict(expected),found)
                self.assertEqual(got["nodes"],{k:sorted(nodes[k]) for k in tree.pre})
                self.assertEqual(int(got["topologies"]),sum(expected.values()))
                self.assertEqual(set(got["gains_possible_on_every_tree"]),
                                 set.intersection(*({g for g,l in pairs} for _,pairs,_ in expected)))

    def test_exchangeable_children(self):
        # Identical child distributions, each with 3 distinguished descendant taxa.
        children={"root":["u","v","w","q"]}
        data={}
        for i,k in enumerate(children["root"]):
            children[k]=[k+str(x) for x in range(3)]
            data[k+str(i%3)]=1
            data[k+str((i+1)%3)]=0
        value=infer(children,"root",data)
        self.assertEqual(int(value["topologies"]),ways(4)*ways(3)**4)
        self.assertEqual(len({tuple(value["nodes"][x]) for x in children["root"]}),1)
        for k,x in data.items():
            self.assertEqual(value["nodes"][k],[x])

    def test_large_fan_exact_integer(self):
        value=infer({"r":[str(i) for i in range(17)]},"r",{})
        self.assertEqual(int(value["topologies"]),191898783962510625)
        self.assertEqual(value["classes"][0]["gains_losses"],[[0,0]])
        self.assertEqual(value["possible_gains"],[0])
        self.assertTrue(all(s==[0] for s in value["nodes"].values()))

    def test_bad_query(self):
        for obs in ({"r":0},{"q":1},{"a":2}):
            with self.assertRaises(ValueError):
                infer({"r":["a","b"]},"r",obs)
        with self.assertRaises(ValueError):
            infer({"r":["a"]},"r",{})
        with self.assertRaises(ValueError):
            infer({"r":["a","b"]},"r",{},costs=((0,-1),(1,0)))

    def test_migration_from_frozen_02(self):
        old=read_document(ROOT/"data/history/r20261226.6.tel.json.gz")
        new=upgrade(old,"upgraded.03")
        from tibo.study_schema import KINDS
        self.assertEqual(new,{**old,**{key:[] for key in KINDS},"tel":"0.16.0","extents":[],"ensembles":[],"inferences":[],"extensions":[],"assemblies":[],"spectra":[],"release":"upgraded.03"})
        self.assertEqual(decode(encode(new)),new)
        self.assertEqual(old["tel"],"0.2.0")
        measured=next(r for r in old["reconstructions"] if r.get("matrix") and r["method"]=="sankoff")
        measured["method"]="binary_refinements"
        with self.assertRaises(ValueError):
            validate(old)
