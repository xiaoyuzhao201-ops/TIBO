"""G40/41. Exhaustive small Horn models, unrooted counting, and real evidence roundtrips."""
import gzip
import io
import json
import subprocess
import tempfile
import unittest
from collections import Counter
from itertools import combinations,product
from pathlib import Path
from types import SimpleNamespace

from tibo import ROOT
from tibo.boundary import context
from tibo.boundary_counts import CELL,compile_counter,contents,ledger
from tibo.boundary_input import Claim,Design,intervals
from tibo.boundary_logic import Closure,Framework
from tibo.boundary_scores import classify,measure,flags
from tibo.boundary_trace import supports
from tibo.quartet_rows import direction,distances,integers
from tibo.sensitivity_read import apply_delta,reconstruct
from tibo.sensitivity_results import RESULTS,reference
from tibo.systematics import rows
from tibo.systematics.tree import Index

FIX=json.loads((ROOT/"tests/fixtures/g40/constraints.json").read_text())
TREES=json.loads((ROOT/"tests/fixtures/g39/cases.json").read_text())


def mock():
    tree=Index(dict(id=n,parent=p,sample="" if n in FIX["bands"] else n) for n,p in FIX["nodes"])
    blocks={b:frozenset(us) for b,us in FIX["blocks"].items()}
    claims={}
    for n,stages in FIX["bands"].items():
        bands=tuple(map(frozenset,stages))
        high=frozenset().union(*(blocks[b] for stage in bands for b in stage))
        ways=1+sum(2**len(stage)-1 for stage in bands)
        claims[n]=Claim(n,n,"many",True,frozenset(),high,bands,ways,())
    return SimpleNamespace(tree=tree,blocks=blocks,claims={"test":claims})


class LogicalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d=mock()
        cls.frame=Framework(cls.d,"test")
        cls.assignments=[]
        f=cls.frame
        for v in product((0,1),repeat=len(f.id)):
            x={key for key,i in f.id.items() if v[i]}
            # Independent check in terms of actual unit sets.
            members={n:set().union(*(cls.d.blocks[b] for q,b in x if q==n)) for n in f.nodes}
            if any(not members[c]<=members[p] for c,p in f.parent.items() if p):
                continue
            if members["a"]&members["b"]:
                continue
            if any(any((n,b) in x for b in later) and any((n,b) not in x for b in prior)
                   for n,c in f.nodes.items() for prior,later in combinations(c.bands,2)):
                continue
            cls.assignments.append((v,members))

    def test_all_projections_and_conflicts(self):
        f=self.frame
        literals=list(product(range(len(f.id)),("in","out")))
        for length in range(4):
            for terms in combinations(literals,length):
                res=f.closure.solve(terms)
                allowed=[(v,m) for v,m in self.assignments if all(v[i]==(s=="in") for i,s in terms)]
                self.assertEqual(res.feasible,bool(allowed))
                if allowed:
                    self.assertEqual(res.yes,{i for i in range(len(f.id)) if all(x[i] for x,_ in allowed)})
                    self.assertEqual(res.no,{i for i in range(len(f.id)) if not any(x[i] for x,_ in allowed)})
                    for n in f.nodes:
                        lo,hi,count=f.bounds(n,res)
                        members={frozenset(m[n]) for _,m in allowed}
                        self.assertEqual((lo,hi,count),(frozenset.intersection(*members),frozenset.union(*members),len(members)))
                        self.assertIn(lo,members)
                        self.assertIn(hi,members)
                    proof=list(supports(f,res,f.nodes))
                    self.assertEqual({f.id[r["node"],r["block"]] for r in proof},res.yes|res.no)
                    for item in proof:
                        j=f.id[item["source_node"],item["source_block"]]
                        k=f.id[item["node"],item["block"]]
                        single=f.closure.solve([(j,item["source_action"])])
                        self.assertIn(k,single.yes if item["action"]=="in" else single.no)
                else:
                    conflicts={frozenset(pair) for pair in combinations(terms,2)
                              if not any(all(v[i]==(s=="in") for i,s in pair) for v,_ in self.assignments)}
                    self.assertEqual(conflicts,{frozenset(k) for k in res.conflicts})
                    repaired=f.closure.solve(terms,True)
                    self.assertTrue(repaired.feasible)
                    self.assertEqual(repaired.deferred,frozenset().union(*conflicts))

    def test_falsifiable_paths(self):
        f=self.frame
        for scenario in FIX["incompatible"]:
            result=f.closure.solve([(f.id[n,b],s) for n,b,s in scenario])
            self.assertFalse(result.feasible)
            self.assertEqual(len(list(f.conflicts(result))),1)
        with self.assertRaises(ValueError):
            Closure([(0,)],[])
        with self.assertRaises(ValueError):
            Closure([(),(),(0,1)],[[0,1]])
        with self.assertRaises(ValueError):
            f.closure.solve([(0,"not_an_action")])
        with self.assertRaises(ValueError):
            f.bounds("r",result)

    def test_intervals_and_splits(self):
        sizes={k:len(v) for k,v in self.d.blocks.items()}
        index={u:k for k,v in self.d.blocks.items() for u in v}
        with self.assertRaises(ValueError):
            intervals([(set(a),set(b)) for a,b in FIX["bad_intervals"]],sizes,index)
        with self.assertRaises(ValueError):
            intervals([(set(),{next(iter(FIX["blocks"]["A"]))})],sizes,index)
        with self.assertRaises(ValueError):
            intervals([(set(),set()),(self.d.blocks["A"],self.d.blocks["A"])],sizes,index)


class IntegerTests(unittest.TestCase):
    def test_g40_cpp_even_on_unresolved_and_missing(self):
        g=TREES
        def line(items):
            return " ".join(map(str,[len(items),*items]))
        def query(trees,extraneous=""):
            text=[f"9 {len(trees)} 1",line(g["L"]+g["R"]+g["C"]+g["D"]),*trees]
            text.extend(line(g[k]) for k in ("L","R","C","e"))
            return ("\n".join(text)+"\n"+extraneous).encode()
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/"counter"
            compile_counter(exe)
            out=subprocess.run([str(exe)],input=query(g["trees"]),check=True,capture_output=True).stdout
            for tree in g["bad_trees"]:
                self.assertNotEqual(subprocess.run([str(exe)],input=query([tree]),capture_output=True,check=False).returncode,0)
        stream=CELL.iter_unpack(out)
        for q in ("O","I"):
            for raw in g["trees"]:
                mat=distances(integers(raw.encode()))
                for u in g["e"]:
                    chosen=([u],g["L"]+g["R"],g["C"],g["D"]) if q=="O" else (g["L"],g["R"],[u],g["C"])
                    parts=[set(x)&mat.keys() for x in chosen]
                    counts=Counter(direction(mat,*x) for x in product(*parts))
                    self.assertEqual(next(stream),tuple(map(len,parts))+tuple(counts[i] for i in range(4)))
        self.assertIsNone(next(stream,None))

    def test_parity_missing_and_ties(self):
        self.assertEqual(classify(FIX["odd_tests"]),(4,"A",2,"A",2,"A"))
        self.assertEqual(classify(FIX["ties"])[1],"mixed")
        self.assertEqual(classify([]),(0,"missing",0,"missing",0,"missing"))
        self.assertEqual(flags("I","C","C","C"),5)
        self.assertEqual(flags("O","B","B","B"),10)
        self.assertEqual(flags("O","C","C","B"),8)
        self.assertEqual(flags("I","A","A","A"),0)
        for which in ("bad_cell","wrong_e"):
            with self.assertRaises(ValueError):
                measure("O",CELL.pack(*FIX[which]),1,1)
        with self.assertRaises(ValueError):
            measure("O",b"",1,1)

    def test_index_integrity(self):
        body=CELL.pack(*FIX["valid_cell"])*353
        compressed=gzip.compress(body)
        spec=ledger("n","z24-loci","O",1,body)|{"offset":0,"bytes":len(compressed)}
        self.assertEqual(contents(io.BytesIO(compressed),spec),body)
        for bad in ({"offset":-1},{"bytes":len(compressed)+3},{"sha256":"0"*64}):
            with self.assertRaises(ValueError):
                contents(io.BytesIO(compressed),spec|bad)


class Archives(unittest.TestCase):
    def test_delta(self):
        a,b=map(tuple,FIX["delta"])
        empty=a[:3]+("",)
        c=apply_delta([a],[("delete",empty),("replace",b)],3)
        self.assertEqual(c,{b[:3]:b})
        for bad in ([("delete",a)],[("delete",empty)]*2,[("replace",a)],[("add",b)]):
            with self.assertRaises(ValueError):
                apply_delta([a],bad,3)

    def test_real_diagnostic_and_primary(self):
        self.assertEqual(context("g40","working","split")["feasible"],"0")
        self.assertEqual(context("g40","working","split_deferred")["newly_unique"],"174")
        self.assertEqual(context("g40","strict","split")["newly_unique"],"387")
        with self.assertRaises(ValueError):
            context("chen-contracted","working","all")
        self.assertEqual(reconstruct("onekp-uncontracted","members").count("\n"),31434)
        self.assertEqual(list(reference("summary.tsv")),list(rows(RESULTS/"persistence.tsv")))
        with self.assertRaises(ValueError):
            Design(read=lambda key: iter(()))

if __name__=="__main__":
    unittest.main()
