"""Independent brute-force quartet tests for the G23 and G25 counter."""
from itertools import product
from pathlib import Path
import random
import shutil
import subprocess
from tempfile import TemporaryDirectory
import unittest

from tools.g23_replay import CELL, compile_worker, header
from tibo.challenge import adjudicate, outcome, summarize, ROOT23, find, verify
from tools.g23_controls import grouped


def random_tree(rng, leaves):
    """Generate a small tree and ancestral paths without parsing Newick."""
    forest = [(str(i), {i:frozenset()}) for i in sorted(leaves)]
    label = 0
    while len(forest) > 1:
        rng.shuffle(forest)
        size = rng.randint(2, min(len(forest), 5))
        nest, forest = forest[:size], forest[size:]
        result = {}
        for _, branch in nest:
            label += 1
            for i, path in branch.items():
                result[i] = path | {label}
        forest.append(("("+",".join(s for s,_ in nest)+")",result))
    return forest[0][0]+";", forest[0][1]


def exact(paths, active, groups, align):
    """The minimum of the three pair distance sums gives the quartet."""
    a,b,c,exclude = map(set,groups)
    sides = [active & a, active & b, active & c, active-a-b-c-exclude]
    counts = [0]*4
    path = {k:paths[align[k]] for k in active}
    def dist(i,j):
        return len(path[i]^path[j])
    for i,j,k,l in product(*sides):
        scores = [dist(i,j)+dist(k,l),dist(i,k)+dist(j,l),dist(i,l)+dist(j,k)]
        lo,mid,hi = sorted(scores)
        assert mid == hi
        counts[3 if lo==hi else scores.index(lo)] += 1
    return tuple(map(len,sides)) + tuple(counts)


@unittest.skipUnless(shutil.which("c++"),"requires a C++17 compiler")
class FourWay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.bin = Path(cls.tmp.name)/"check"
        compile_worker(cls.bin)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_small_multifurcations(self):
        rng = random.Random(8027)
        n = 15
        perm = list(range(1,n+1))
        rng.shuffle(perm)
        m = dict(enumerate(perm,1))
        query = []
        for _ in range(45):
            g = list(range(1,n+1))
            rng.shuffle(g)
            arms = [[g[i]] for i in range(3)]+[[]]
            for v in g[3:]:
                k = rng.randrange(6)
                if k < 4:
                    arms[k].append(v)
            query.append(("toy",arms))
        # The same masks written as complements and as selected sets must
        # agree. Include empty and full D explicitly, then alternate modes.
        query.extend([("empty",[[1],[2],[3],list(range(4,n+1))]),
                      ("full",[[1],[2],[3],[]])])
        buf = list(header(n,n,list(m.items()),query))
        explicit = []
        modes = {}
        for idx, (_, arms) in enumerate(query):
            included = sorted(set(m).difference(*arms))
            modes[idx] = idx%2 == 1 or idx >= 45
            explicit.append((idx,arms[:3]+[included] if modes[idx] else arms))
        extra = list(header(n,n,list(m.items()),explicit,modes))
        offset = len(buf)
        target = []
        for i in range(31):
            full = sorted(m)
            a = set(rng.sample(full, rng.randint(5,n)))
            b = set(rng.sample(full, rng.randint(6,n)))
            c = set(rng.sample(sorted(b), rng.randint(4,len(b))))
            ta,pa = random_tree(rng,a)
            tb,pb = random_tree(rng,b)
            tc,_ = random_tree(rng,c)
            form = i%4
            left, right, mask = form!=1, form!=0, form==3
            buf.append(f"{ta if left else '-'} {tb if right else '-'} {tc if mask else '-'}\n")
            eligible = {x for x,v in m.items() if (not left or x in a) and
                        (not right or v in b) and (not mask or v in c)}
            for _,groups in query:
                if left:
                    target.append(exact(pa,eligible,groups,{j:j for j in eligible}))
                if right:
                    target.append(exact(pb,eligible,groups,m))
        run = subprocess.run([self.bin],input="".join(buf).encode(),stdout=subprocess.PIPE,check=True)
        self.assertEqual(list(CELL.iter_unpack(run.stdout)),target)
        run = subprocess.run([self.bin,"--d-lists"],
                             input="".join(extra+buf[offset:]).encode(),
                             stdout=subprocess.PIPE,check=True)
        self.assertEqual(list(CELL.iter_unpack(run.stdout)),target)
        self.assertTrue(any(r[-1] for r in target))
        self.assertTrue(all(any(r[j] for r in target) for j in range(4,7)))

    def test_rejects_invalid_inputs(self):
        correct = "5 5 5 1\n1 1 2 2 3 3 4 4 5 5\n1 1 1 2 1 3 0\n((1,2),3,4,5); - -\n"
        for flag in ("-1","2","invalid"):
            bad = correct.replace("\n1 1 1 2",f"\n{flag} 1 1 1 2")
            run = subprocess.run([self.bin,"--d-lists"],input=bad.encode(),capture_output=True)
            self.assertNotEqual(run.returncode,0)
        for bad in (correct.replace("2 2","2 1",1),correct.replace("1 3 0","1 2 0"),
                    correct.replace("2),3","3),3"),correct.replace("4,5","4,6"),
                    correct.replace("5); - -","5); (1,2,3,4); (1,2,5);")):
            with self.subTest(bad=bad):
                run = subprocess.run([self.bin],input=bad.encode(),capture_output=True)
                self.assertNotEqual(run.returncode,0)
                self.assertTrue(run.stderr)


class Decisions(unittest.TestCase):
    def test_unresolved_quartets_and_deleting_one(self):
        yes=(1,1,1,4,3,0,0,1)
        tie=(1,1,1,4,2,1,0,1)
        none=(0,1,1,4,0,0,0,0)
        self.assertEqual(summarize([none])["vote"],"missing")
        self.assertEqual(summarize([yes,none])["vote"],"single")
        self.assertEqual(summarize([yes,tie])["vote"],"mixed")
        self.assertEqual(summarize([yes,yes,tie])["vote"],"xz")
        self.assertEqual(summarize([yes,yes,tie])["unresolved"],"0.25")
        with self.assertRaisesRegex(ValueError,"sum"):
            summarize([(1,1,1,4,3,1,1,0)])

    def test_no_published_veto(self):
        r=dict(node="toy",id="toy",local="1",opposing="",confirming="nuclear",
               tree_chen="absent",tree_onekp="absent",tree_nuclear="conflict",
               published="0",genetic="1",no_contrary="1")
        winner=dict(primary=1, verdict="supports", first="supports", second="supports")
        open_test=dict(winner,verdict="insufficient")
        bad=dict(winner,verdict="counter")
        ignored=dict(bad,primary=0)
        self.assertEqual(adjudicate(r,[winner,ignored])["challenged"],1)
        self.assertEqual(adjudicate(r,[])["working"],1)
        self.assertEqual(adjudicate(r,[])["challenged"],0)
        self.assertEqual(adjudicate(r,[winner,open_test])["challenged"],0)
        self.assertEqual(adjudicate(r,[winner,open_test])["replicated"],1)
        self.assertEqual(adjudicate(r,[winner,bad])["working"],0)
        opposed = dict(r,opposing="z24",genetic="0",no_contrary="0")
        self.assertEqual(adjudicate(opposed,[winner])["working"],0)
        self.assertEqual(outcome("xz","yz"),"counter")
        self.assertEqual(outcome("single","xy"),"counter")
        self.assertEqual(outcome("single","xz"),"insufficient")
        self.assertEqual(outcome("mixed","xz"),"unresolved")

    def test_connected_reuse(self):
        self.assertEqual(grouped({"b":{1},"a":{3},"d":set(),"c":{1,3}}),
                         dict(a="a",b="a",c="a",d="d"))

    def test_reproduce_publication(self):
        verify(ROOT23/"inputs",ROOT23/"results")
        leaf=find(ROOT23/"results","i10-n01283")
        self.assertEqual(leaf["decision"]["challenged"],"1")
        self.assertEqual(leaf["decision"]["stable_support"],"0")
        self.assertEqual(leaf["candidate"]["published"],"0")


if __name__ == "__main__":
    unittest.main()
