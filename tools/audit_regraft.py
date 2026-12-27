"""Independent insertion audit on public numerical topologies, no sequence input."""
import argparse
from array import array
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations
from math import comb, lcm
from pathlib import Path
import gzip
import random
import re
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TREE = ROOT/"data/inference/joint8/solution.nwk"
GENES = ROOT/"data/loci"
WORK = ROOT/".work/audit-regraft"
DOCS = ROOT/"docs/research"
FOCAL = (37,985,1099,1218,1359,1576,1831,17018,14079,2125,18449,19712,19713,19714)
TARGET = 17018


class Index:
    """Explicit graph. Negative nodes identify internal lower endpoints."""
    def __init__(self,text,pivot=None):
        self.text = text
        self.adj = {}
        self.parent = {}
        self.children = {}
        self.address = {}
        self.order = []
        self.leaf = {}
        stack = []
        for symbol in re.findall(r"\d+|[()]",text):
            if symbol==")":
                stack.pop()
                continue
            key = -len(self.adj)-1 if symbol=="(" else int(symbol)
            assert key not in self.adj
            self.children[key] = []
            self.adj[key] = set()
            if stack:
                self.edge(key,stack[-1])
                self.children[stack[-1]].append(key)
                self.parent[key] = stack[-1]
            if key<0:
                stack.append(key)
            else:
                self.leaf[key] = key
        if pivot is not None:
            root,last = self.children.pop(-1)
            assert last==pivot
            self.adj.pop(-1)
            self.adj[root].remove(-1)
            self.adj[pivot].remove(-1)
            self.edge(pivot,root)
            self.parent[root] = pivot
            self.parent.pop(pivot)
            self.order = [v for v in self.adj if v!=pivot]
            self.address = {v:i for i,v in enumerate(self.order,1)}
            self.visit = [1]+[self.address[c] for v in self.order for c in self.children[v]]
            assert len(set(self.visit))==len(self.visit)==2*len(self.leaf)-3
        assert not stack and all(len(q)==(1 if v>0 else 3) for v,q in self.adj.items())

    def edge(self,x,y):
        self.adj[x].add(y)
        self.adj[y].add(x)

    def positions(self,x):
        old, = self.adj[x]
        invalid = {self.address[v] for v in self.children[old]}
        assert len(invalid)==2
        return self.address[old],[j for j in self.visit if j not in invalid]

    def distance(self,origin,target):
        def ancestors(j):
            path = []
            v = self.order[j-1]
            while v in self.parent:
                path.append(v)
                v = self.parent[v]
            return path
        a,b = ancestors(origin),ancestors(target)
        while a and b and a[-1]==b[-1]:
            a.pop()
            b.pop()
        return len(a)+len(b)-int(bool(a and b))


def stream(folder,ref,genes,tips):
    exe = folder/"audit"
    with (folder/"in").open("wb") as sink:
        sink.write((" ".join(map(str,[len(ref.leaf),len(tips),*tips]))+"\n").encode())
        sink.write(ref.text.encode()+b"\n")
        for locus,s in genes:
            sink.write(str(locus).encode()+b" "+s.encode()+b"\n")
    with (folder/"in").open("rb") as source,subprocess.Popen(
            [exe],stdin=source,stdout=subprocess.PIPE) as proc:
        while data:=proc.stdout.read(24):
            locus,tip,n = struct.unpack("<3q",data)
            raw = array("q",[0])
            raw.frombytes(proc.stdout.read(len(ref.order)*8))
            assert len(raw)==len(ref.order)+1
            yield locus,tip,n,raw
        assert proc.wait()==0


def summarize(ref,tip,values,genes,total):
    old,positions = ref.positions(tip)
    assert all(values[i]==values[old] for i in set(ref.visit)-set(positions))
    rank = sorted(positions,key=values.__getitem__,reverse=True)
    best = rank[0]
    next_edge = next((i for i in rank if values[i]<values[best]),None)
    return dict(tip=tip,genes=genes,total=total,original_edge=old,best_edge=best,
                best_count=sum(values[i]==values[best] for i in rank),
                gain=values[best]-values[old],lower_edge=next_edge,
                gap=values[best]-values[next_edge] if next_edge else None,
                from_pivot=values[old]-values[1])


def collect(folder,focus):
    text = TREE.read_text().strip()
    ref = Index(text,20476)
    assert set(ref.leaf)==set(range(1,20486))
    covered = {}
    def genes():
        with gzip.open(GENES/"topologies.tsv.gz","rt") as f:
            assert next(f)=="locus\ttree\n"
            for name,line in zip((GENES/"genes.txt").read_text().splitlines(),f,strict=True):
                code,s = line.split()
                assert code==name
                numeric = set(map(int,re.findall(r"\d+",s)))
                assert len(numeric)==s.count(",")+1
                for tip in numeric.intersection(focus):
                    covered[int(code),tip] = len(numeric)
                if numeric.intersection(focus):
                    yield int(code),s
    scores = {x:[0]*(1+len(ref.order)) for x in focus}
    counts,total = Counter(),Counter()
    detail = {}
    for gene,tip,n,values in stream(folder,ref,genes(),focus):
        assert n==covered.pop((gene,tip))
        scores[tip] = [a+b for a,b in zip(scores[tip],values,strict=True)]
        counts[tip] += 1
        total[tip] += comb(n-1,3)
        if tip==TARGET:
            detail[gene] = (values,n)
    assert not covered
    summary = {x:summarize(ref,x,scores[x],counts[x],total[x]) for x in focus}
    for row in summary.values():
        print(*row.values(),flush=True)
    return ref,scores,summary,detail


def compare(folder,scores,summary,detail):
    with (folder/"focal.tsv").open() as f:
        ids = set()
        for line in f:
            i,*nums = map(int,line.split())
            assert i not in ids
            ids.add(i)
            for tip,value in zip(FOCAL,nums,strict=True):
                if tip in scores:
                    assert scores[tip][i]-scores[tip][1]==value,(tip,i)
        assert ids==set(range(1,40968))
    with (folder/"pilot.tsv").open() as f:
        rows = {int(r["tip"]):{k:int(v) if v else None for k,v in r.items()}
                for r in csv.DictReader(f,delimiter="\t")}
        assert all(rows[t]==r for t,r in summary.items())
    r = summary[TARGET]
    if (folder/"pagothyra-delta.tsv").exists():
        with (folder/"pagothyra-delta.tsv").open() as f:
            check = {int(x["locus"]):int(x["delta"]) for x in csv.DictReader(f,delimiter="\t")}
            assert check=={g:v[r["best_edge"]]-v[r["original_edge"]] for g,(v,n) in detail.items()}
    print("All cached positions, summaries verified",len(ids)*len(summary),flush=True)


def distances(graph):
    d = {}
    for i in graph:
        if i<0:
            continue
        queue = [(i,None,0)]
        for j,p,n in queue:
            if j>0:
                d[i,j] = n
            queue.extend((k,j,n+1) for k in graph[j] if k!=p)
    return d


def quartet(d,x,a,b,c):
    lengths = [d[x,a]+d[b,c],d[x,b]+d[a,c],d[x,c]+d[a,b]]
    assert sorted(lengths)[0]<sorted(lengths)[1]==max(lengths)
    return lengths.index(min(lengths))


def graft(ref,tip,edge):
    adj = {k:set(v) for k,v in ref.adj.items()}
    old, = adj[tip]
    v = ref.order[edge-1]
    p = ref.parent[v]
    if old not in (v,p):
        a,b = adj[old]-{tip}
        for x,y in ((v,p),(a,old),(b,old)):
            adj[x].remove(y)
            adj[y].remove(x)
        for x,y in ((v,old),(p,old),(a,b)):
            adj[x].add(y)
            adj[y].add(x)
    return adj


def toy(folder):
    rng = random.Random(20261226)
    def shape(ids,degree):
        pool = list(map(str,ids))
        rng.shuffle(pool)
        while len(pool)>degree:
            pool.append("("+pool.pop()+","+pool.pop()+")")
            rng.shuffle(pool)
        return "("+",".join(pool)+")"
    placements = observations = 0
    for n in range(4,11):
        labels = list(range(1,n+1))
        for repeat in range(3):
            text = "("+shape(labels[:-1],2)+","+str(n)+");"
            ref = Index(text,n)
            genes = [(m,shape(rng.sample(labels,m),3)+";") for m in range(3,n+1)]
            cases = {m:Index(s) for m,s in genes}
            observed = set()
            for gene,x,size,values in stream(folder,ref,genes,labels):
                observed.add((gene,x))
                g = cases[gene]
                assert size==len(g.leaf)
                dg = distances(g.adj)
                triples = list(combinations(sorted(g.leaf.keys()-{x}),3))
                for j in ref.visit:
                    dx = distances(graft(ref,x,j))
                    score = sum(quartet(dg,x,*t)==quartet(dx,x,*t) for t in triples)
                    assert values[j]==score,(n,repeat,gene,x,j)
                    placements += 1
                    observations += len(triples)
            assert observed=={(m,k) for m,t in cases.items() for k in t.leaf}
    print("Toy absolute placements, explicit quartets",placements,observations,flush=True)


def optimum(ref,tip,values):
    old,positions = ref.positions(tip)
    top = max(values[i] for i in positions)
    best = sorted(i for i in positions if values[i]==top)
    lower = max((values[i] for i in positions if values[i]<top),default=None)
    return top,best,(top-lower if lower is not None else "")


def subsets(ref,detail,preferred):
    old,positions = ref.positions(TARGET)
    loci = sorted(detail)
    assert len(loci)==9
    reports = []
    def extend(chosen,last,prior):
        for j in range(last+1,len(loci)):
            included = chosen+[loci[j]]
            v = detail[loci[j]][0]
            current = [a+b for a,b in zip(prior,v,strict=True)]
            high = max(current[i] for i in positions)
            best = sorted(i for i in positions if current[i]==high)
            reports.append(dict(size=len(included),loci=",".join(map(str,included)),
                best_edges=",".join(map(str,best)),ties=len(best),gain=high-current[old],
                panel_gain=current[preferred]-current[old],panel_deficit=high-current[preferred],
                nearest_to_panel=min(ref.distance(preferred,i) for i in best)))
            extend(included,j,current)
    extend([],-1,[0]*(len(ref.order)+1))
    assert len(reports)==511
    for k in range(1,10):
        z = [r for r in reports if r["size"]==k]
        print("size / total / panel optimal / panel beats old / unique / max distance",
              k,len(z),sum(r["panel_deficit"]==0 for r in z),
              sum(r["panel_gain"]>0 for r in z),sum(r["ties"]==1 for r in z),
              max(r["nearest_to_panel"] for r in z),flush=True)
    return sorted(reports,key=lambda r:(r["size"],r["loci"]))


def locus_table(ref,detail,scores,preferred):
    baseline,available = ref.positions(TARGET)
    runner = max((i for i in available if scores[i]<scores[preferred]),key=scores.__getitem__)
    rows = []
    den = lcm(*(comb(n-1,3) for v,n in detail.values()))
    equal = [0]*len(scores)
    for gene,(v,n) in sorted(detail.items()):
        total = comb(n-1,3)
        equal = [a+b*(den//total) for a,b in zip(equal,v,strict=True)]
        top,choices,_ = optimum(ref,TARGET,v)
        omit = [a-b for a,b in zip(scores,v,strict=True)]
        hi,keep,gap = optimum(ref,TARGET,omit)
        rows.append(dict(locus=gene,tips=n,possible=total,original=v[baseline],panel=v[preferred],
                         delta=v[preferred]-v[baseline],runner_edge=runner,panel_minus_runner=v[preferred]-v[runner],
                         strictly_better=sum(v[i]>v[preferred] for i in available),
                         individual_optima=",".join(map(str,choices)),
                         individual_gain=top-v[baseline],panel_deficit=top-v[preferred],
                         removed_optima=",".join(map(str,keep)),removed_gain=hi-omit[baseline],
                         removed_gap=gap,removed_panel_deficit=hi-omit[preferred]))
    top,best,gap = optimum(ref,TARGET,equal)
    print("Equal-locus optimum",best,"mean increase",(top-equal[baseline])/(den*len(detail)),flush=True)
    return rows


def report(name,rows,write):
    path = DOCS/f"84-regraft-{name}.tsv"
    if write:
        with path.open("x",encoding="ascii",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with path.open(encoding="ascii") as f:
        assert list(csv.DictReader(f,delimiter="\t"))==[{k:str(v) for k,v in row.items()} for row in rows]


def run(folder,args):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",
                    Path(__file__).with_suffix(".cpp"),"-o",folder/"audit"],check=True)
    toy(folder)
    if args.toy_only:
        return
    focus = (TARGET,) if args.target_only else FOCAL
    ref,scores,summary,detail = collect(folder,focus)
    if args.compare:
        compare(args.compare,scores,summary,detail)
    if not args.target_only:
        rows = []
        for x in focus:
            v = scores[x]
            checksum = sha256(array("q",(z-v[1] for z in v[1:])).tobytes()).hexdigest()
            rows.append(dict(**summary[x],involving_original=v[summary[x]["original_edge"]],
                             involving_best=v[summary[x]["best_edge"]],curve_sha256=checksum))
        report("focal",rows,args.write)
    best = summary[TARGET]["best_edge"]
    report("loci",locus_table(ref,detail,scores[TARGET],best),args.write)
    report("subsets",subsets(ref,detail,best),args.write)


if __name__=="__main__":
    if not __debug__ or sys.byteorder!="little" or array("q").itemsize!=8:
        raise SystemExit("Requires assertions and little-endian int64.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare",type=Path,help="optional directory with focal.tsv and pilot.tsv")
    p.add_argument("--toy-only",action="store_true")
    p.add_argument("--target-only",action="store_true")
    p.add_argument("--write",action="store_true",help="create new report files only, refusing overwrites")
    args = p.parse_args()
    WORK.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as td:
        run(Path(td),args)
