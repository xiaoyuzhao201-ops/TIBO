"""Recover quartet resolution by induced splits, with no use of median counts."""
from itertools import product
from unittest import TestCase
from tibo.systematics.flank import quartets,away_from_a,compare
from tibo.locus_science import parse_tree


def enumerate_four(partitions,labels):
    sides=[[1<<(x-1) for x,b in labels.items() if b==k] for k in range(4)]
    count=[0]*4
    for a,b,c,d in product(*sides):
        terms=a+b+c+d
        active={m&terms for m in partitions if (m&terms).bit_count()==2}
        matches=[bool({pair,terms-pair}&active) for pair in [a+b,a+c,b+c]]
        assert sum(matches)<=1
        count[matches.index(True) if any(matches) else 3]+=1
    return tuple(map(len,sides))+tuple(count)


class Flank(TestCase):
    def test_all_partitions_with_missing(self):
        for tree in ("(1,2,(3,(4,(5,6))));","((2,3,4),1,6,5);","(1,2,3,4,5,6);"):
            splits=set()
            parse_tree(tree,6,splits)
            for state in product(range(5),repeat=6):
                if len(set(state)-{4})<4:
                    continue
                labels={i:s for i,s in enumerate(state,1) if s!=4}
                self.assertEqual(enumerate_four(splits,labels),quartets(tree,labels))

    def test_identical_quartet_contingency(self):
        trees=["(1,2,(3,(4,(5,6))));","(2,4,5,(1,3,6));","(1,4,6,5,2,3);","(3,(4,5),(6,2));"]
        sets=[]
        seen=[]
        for tree in trees:
            splits=set()
            seen.append(parse_tree(tree,6,splits))
            sets.append(splits)
        ids={i:1<<(i-1) for i in range(1,7)}
        for a in ids:
            for values in product(range(1,4),repeat=5):
                if len(set(values))<3:
                    continue
                labels=dict(zip([i for i in ids if i!=a],values))
                labels[a]=0
                sides=tuple(sum(ids[i] for i,k in labels.items() if k==v) for v in range(3))
                parts=[away_from_a(t,ids,sides) for t in trees]
                for left,right in [(0,1),(1,2),(2,0),(3,1)]:
                    observed=seen[left]&seen[right]
                    counts,matrix=compare(parts[left],parts[right],sides)
                    view=[[i for i in observed if labels[i]==k] for k in range(4)]
                    self.assertEqual(counts,tuple(map(len,view)))
                    expected=[0]*16
                    for q in product(*view):
                        subset={i:labels[i] for i in q}
                        u,v=(enumerate_four(sets[j],subset)[4:].index(1) for j in (left,right))
                        expected[4*u+v]+=1
                    self.assertEqual(tuple(expected),matrix)

    def test_missing_directions(self):
        self.assertEqual(quartets("(2,(3,4),1);",{2:1,3:1,4:0,5:3}),(1,2,0,0,0,0,0,0))
        self.assertEqual(quartets("(2,(3,4),1);",{}),(0,)*8)
