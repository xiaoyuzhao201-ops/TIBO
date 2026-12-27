"""Independent exact comparisons of three rooting edges using rooted colour triples.

Only numeric Newick, topology identifiers and verification tables are read.
Works with local archived copies. No compiled routines or search code required.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
import csv
import gzip
import json
import io
from hashlib import sha256
from itertools import combinations
from math import comb
import os
from pathlib import Path
import random
import re

BASE = Path(__file__).resolve().parents[1]
LOC = BASE/"data/loci"
REPORT = BASE/"docs/research"
N = 20475
EXT = range(N+1,N+11)
ROOTS = (1,40,994)
AUSTRO = set(range(18,28))
TOKEN = re.compile(r"[()]|[0-9]+")


def rows(p):
    with (gzip.open if p.suffix==".gz" else open)(p,"rt") as f:
        yield from csv.DictReader(f,delimiter="\t")


def read_tree(text):
    stack = []
    for t in TOKEN.findall(text):
        if t=="(":
            stack.append([])
        elif t==")":
            v = tuple(stack.pop())
            if not stack:
                return v
            stack[-1].append(v)
        else:
            stack[-1].append(int(t))
    raise ValueError("incomplete tree")


def bit(i):
    return 1<<(i-1)


def mask(values):
    return sum(bit(x) for x in values)


def splits(tree,n):
    """Retain all nonempty edge splits oriented away from terminal 1."""
    full = (1<<n)-1
    collection = set()
    def visit(u):
        if isinstance(u,int):
            b = bit(u) if u<=n else 0
        else:
            b = 0
            for v in u:
                a = visit(v)
                assert not b&a
                b |= a
        if 0<b<full:
            collection.add(full^b if b&1 else b)
        return b
    assert visit(tree)==full and len(collection)==2*n-3
    return collection


def sectors(n,edges,positions):
    """Collapse arms branching off the minimal subtree spanned by the targets."""
    full = (1<<n)-1
    targets = [full^q if q&1 else q for q in positions]
    assert all(k in edges for k in targets)
    paths = [x for x in edges if any(x&t==t for t in targets)]
    classes = defaultdict(list)
    for v in range(1,n+1):
        b = bit(v)
        classes[tuple(bool(x&b) for x in paths)].append(v)
    groups = list(classes.values())
    for g in groups:
        s = mask(g)
        assert (full^s if s&1 else s) in edges
    # At a new root on edge T the strict ancestors of T reverse.
    # The two sides of T are both rooted clusters.
    weights = defaultdict(list)
    for i,j,k in combinations(range(len(groups)),3):
        a,b,c = [bit(groups[y][0]) for y in (i,j,k)]
        triple = a|b|c
        winners = []
        for t in targets:
            selected = set()
            for e in [*paths,full^t]:
                side = full^e if e!=t and e&t==t else e
                pair = side&triple
                if pair.bit_count()==2:
                    selected.add(pair)
            win, = selected
            winners.append(win)
        for p,q,r,h in ((i,j,k,a|b),(i,k,j,a|c),(j,k,i,b|c)):
            delta = [int(y==h)-int(winners[0]==h) for y in winners[1:]]
            if any(delta):
                weights[p,q].append((r,*delta))
                weights[q,p].append((r,*delta))
    return groups,weights


class Compact:
    """Collapse monochromatic subtrees, preserving all exterior tips."""
    def __init__(self,text,colour,m):
        self.count = [0]*m
        self.out = {}
        self.observed = set()
        stack = []
        for t in TOKEN.findall(text):
            if t=="(":
                stack.append([])
            elif t==")":
                children = stack.pop()
                q = children[0][0]
                if q>=0 and all(v[0]==q for v in children):
                    v = (q,sum(c[1] for c in children),None)
                else:
                    v = (-1,children,None)
                if not stack:
                    break
                stack[-1].append(v)
            else:
                x = int(t)
                assert x not in self.observed
                self.observed.add(x)
                c = colour.get(x,-2)
                if c>=0:
                    self.count[c] += 1
                stack[-1].append((c,1,x))
        self.graph,self.kind,self.mass,self.label = [],[],[],[]
        def attach(v,p):
            i = len(self.graph)
            self.graph.append([])
            self.kind.append(v[0])
            self.mass.append(0 if v[0]<0 else v[1])
            self.label.append(v[2])
            if p>=0:
                self.graph[p].append(i)
                self.graph[i].append(p)
            if v[0]==-2:
                self.out[v[2]]=i
            if v[0]==-1:
                for child in v[1]:
                    attach(child,i)
        attach(v,-1)

    def scores(self,x,weights,group):
        """Root at x. Count matching triples by the LCA of their close pair."""
        total = self.count
        ingroup_n = sum(total)
        delta = [0,0,0]
        sisters = {}
        def dfs(v,p):
            children = [u for u in self.graph[v] if u!=p]
            if not children:
                return {self.kind[v]:self.mass[v]} if self.mass[v] else {}
            a,b = children
            left,right = dfs(a,v),dfs(b,v)
            pooled = left.copy()
            for j,z in right.items():
                pooled[j] = pooled.get(j,0)+z
            for i,y in left.items():
                for j,z in right.items():
                    for k,d,e in weights.get((i,j),()):
                        # One member in each child; third member outside.
                        count = y*z*(total[k]-pooled.get(k,0))
                        delta[0] += d*count
                        delta[1] += e*count
                        if group in (i,j,k):
                            delta[2] += d*count
            if left and right and sum(pooled.values())==ingroup_n:
                assert "single" not in sisters
                sisters["single"] = int(any(t=={group:total[group]} for t in (left,right)))
            return pooled
        leaf = self.out[x]
        centre, = self.graph[leaf]
        final = dfs(centre,leaf)
        assert [final.get(i,0) for i in range(len(total))]==total
        direct = [v for v in self.graph[centre] if v!=leaf]
        # With at least three distinct ingroup colours the Newick root
        # can lie inside a homogeneous arm, so check both directions.
        def unpruned(v,p):
            if self.kind[v]>=0:
                return self.mass[v] if self.kind[v]==group else -1
            if self.kind[v]==-2:
                return -1
            count = 0
            for u in self.graph[v]:
                if u!=p:
                    q = unpruned(u,v)
                    if q<0:
                        return -1
                    count += q
            return count
        sisters["full"] = int(any(unpruned(u,centre)==total[group] for u in direct))
        sisters["pair18"] = int(any(self.label[u]==18 for u in direct))
        return (*delta[:2],sisters,delta[2])


def verify_reference(folder,summary,solution):
    path = folder/"reference.nwk"
    binary = read_tree(path.read_text())
    encoded = []
    def preorder(node,parent):
        encoded.append(f"{parent} {node if isinstance(node,int) else 0}\n")
        here = len(encoded)
        if not isinstance(node,int):
            for child in node:
                preorder(child,here)
    preorder(binary[0],0)
    blob = f"{N+1} {len(encoded)}\n"+"".join(encoded)
    assert sha256(blob.encode()).hexdigest()==summary["reference_sha256"]
    edges = splits(read_tree(path.read_text()),N)
    assert len(edges)==summary["edges"]
    if solution:
        assert sha256(solution.read_bytes()).hexdigest()==summary["input"]
        assert edges==splits(read_tree(solution.read_text()),N)
        print("All induced splits verified",len(edges),flush=True)
    table = {}
    for r in rows(folder/"positions.tsv"):
        ids = set(map(int,r["terminals"].split(",")))
        assert len(ids)==int(r["tip_count"])
        table[int(r["root"])] = ids
    assert set(table)==set(ROOTS) and table[1]=={1} and table[40]==AUSTRO
    # Compare labelled edges, accounting for the two redundant root edges
    # in the supplied orientation (one x1 pendant, one crown complement).
    t = read_tree(path.read_text())
    assert t[0][0]==1 and t[1]==summary["source_pivot"]
    rank = 0
    match = set()
    def lookup(node):
        nonlocal rank
        rank += 1
        i = rank
        b = bit(node) if isinstance(node,int) else lookup(node[0])|lookup(node[1])
        if i in ROOTS[1:]:
            full = (1<<N)-1
            assert mask(table[i]) in (b,full^b)
            match.add(i)
        return b
    match.add(1)
    lookup(t[0])
    assert match==set(ROOTS)
    groups,weights = sectors(N,edges,[mask(table[r]) for r in ROOTS])
    assert len(groups)==6
    print("Six arms",[(len(g),min(g),max(g)) for g in groups],flush=True)
    return {x:i for i,g in enumerate(groups) for x in g},weights


def observe(folder,summary,colours,weights):
    observed = {(r["locus"],int(r["tip"])):r for r in rows(folder/"observations.tsv.gz")}
    table = []
    source = LOC/"topologies.tsv.gz"
    assert sha256(source.read_bytes()).hexdigest()==summary["genes_sha256"]
    loci = (LOC/"genes.txt").read_text().splitlines()
    with gzip.open(source,"rt") as f:
        assert next(f)=="locus\ttree\n"
        for j,(locus,line) in enumerate(zip(loci,f,strict=True)):
            g,s = line.split()
            assert g==locus
            obj = Compact(s,colours,6)
            assert set(obj.out)<=set(EXT)
            n = sum(obj.count)
            for tip in sorted(obj.out):
                a,b,hits,inside = obj.scores(tip,weights,colours[18])
                item = observed.pop((locus,tip))
                triple = (0,a,b)
                assert all(int(item[str(k)])==v for k,v in zip(ROOTS,triple)),(locus,tip,triple)
                assert comb(n,3)==int(item["total"])
                assert int(item["worst"])<=min(triple)<=max(triple)<=int(item["best"])
                count = obj.count[colours[18]]
                table.append(dict(locus=g,half=j%2,exterior=tip,ingroup=n,quartets=comb(n,3),
                                  d40_1=a,d994_1=b,d994_40=b-a,
                                  d40_1_with_18_27=inside,d40_1_without_18_27=a-inside,
                                  observed_18_27=count,
                                  cherry_18=hits["pair18"] if 18 in obj.observed else "",
                                  sister_observed=hits["full"] if count else "",
                                  sister_single=hits["single"] if count else ""))
    assert not observed and len(table)==summary["observations"]
    assert len({v["locus"] for v in table})==summary["genes"]
    assert sum(v["quartets"] for v in table)==summary["quartets"]
    return table


def argmax(v):
    return [key for key,x in zip(ROOTS,v) if x==max(v)]


def totals(items,normalized=False):
    return [0]+[sum(Fraction(row[t],row["quartets"]) if normalized else row[t] for row in items)
                for t in ("d40_1","d994_1")]


def aggregate(folder,summary,table):
    panel = totals(table)
    assert argmax(panel)==summary["root"] and max(panel)==summary["maximum"]
    assert argmax(totals(table,True))==summary["normalized"]
    print("All",panel,flush=True)
    for h in (0,1):
        block = totals([r for r in table if r["half"]==h])
        assert argmax(block)==summary["halves"][h]
        print("Half",h,block,flush=True)
    per_gene = defaultdict(list)
    for r in table:
        per_gene[r["locus"]].append(r)
    for block in per_gene.values():
        assert argmax([i-j for i,j in zip(panel,totals(block))])==[1]
    check = {}
    if (folder/"scores.tsv.gz").is_file():
        check = {int(row["root"]):row for row in rows(folder/"scores.tsv.gz") if int(row["root"]) in ROOTS}
        for i,key in enumerate(ROOTS):
            assert panel[i]==int(check[key]["sum"])
    out = []
    for row in rows(folder/"individual.tsv"):
        tip = int(row["tip"])
        vals = [r for r in table if r["exterior"]==tip]
        sub = totals(vals)
        assert len(vals)==int(row["genes"]) and sum(r["quartets"] for r in vals)==int(row["quartets"])
        if check:
            for k,s in zip(ROOTS,sub):
                assert s==int(check[k][str(tip)])
        assert argmax(sub)==[int(row["best"])] and max(sub)==int(row["gain"])
        norm = argmax(totals(vals,True))
        assert norm==[int(row["normalized"])],(tip,norm,row["normalized"])
        assert argmax([i-j for i,j in zip(panel,sub)])==[int(row["without"])]
        drops = Counter()
        for r in vals:
            winner = argmax([0,sub[1]-r["d40_1"],sub[2]-r["d994_1"]])
            drops.update(winner)
            assert len(winner)==1
        d = dict(tip=tip,genes=len(vals),quartets=int(row["quartets"]),
                 d40_1=sub[1],d994_1=sub[2],d994_40=sub[2]-sub[1],
                 positive40=sum(r["d40_1"]>0 for r in vals),zero40=sum(r["d40_1"]==0 for r in vals),
                 negative40=sum(r["d40_1"]<0 for r in vals),best=argmax(sub)[0],normalized=norm[0],
                 omit_best1=drops[1],omit_best40=drops[40],omit_best994=drops[994])
        for field in ("cherry_18","sister_observed","sister_single"):
            d[field+"_seen"] = sum(r[field]!="" for r in vals)
            d[field] = sum(r[field]==1 for r in vals)
        d["complete_seen"] = sum(r["observed_18_27"]==10 for r in vals)
        d["complete_sister"] = sum(r["observed_18_27"]==10 and r["sister_observed"]==1 for r in vals)
        print(tip,sub,"sign",d["positive40"],d["zero40"],d["negative40"],"norm",norm,
              "drops",drops,"sisters",d["sister_observed"],d["sister_single"],flush=True)
        out.append(d)
    assert [r["tip"] for r in out]==list(EXT)
    return out


def toy():
    # Three explicit insertions of tip 10 into the same nine-tip tree.
    ref = "((1,(2,3)),((4,5),6),(7,(8,9)));"
    trial = ["(((10,1),(2,3)),((4,5),6),(7,(8,9)));",
             "((1,(2,3)),((10,(4,5)),6),(7,(8,9)));",
             "((1,(2,3)),((4,5),6),(10,(7,(8,9))));"]
    g,w = sectors(9,splits(read_tree(ref),9),[bit(1),mask([4,5]),mask([7,8,9])])
    colours = {t:i for i,arm in enumerate(g) for t in arm}
    def distance(s):
        graph = defaultdict(list)
        def add(node):
            if isinstance(node,int):
                return node
            v = -1-len(graph)
            graph[v] = []
            for child in node:
                k = add(child)
                graph[k].append(v)
                graph[v].append(k)
            return v
        add(read_tree(s))
        d = {}
        for t in graph:
            if t>0:
                queue = [(t,None,0)]
                for v,p,n in queue:
                    if v>0:
                        d[t,v] = n
                    for k in graph[v]:
                        if k!=p:
                            queue.append((k,v,n+1))
        return d
    def partner(d,a,b,c):
        values = [d[10,a]+d[b,c],d[10,b]+d[a,c],d[10,c]+d[a,b]]
        assert sorted(values)[0]<sorted(values)[1]==max(values)
        return values.index(min(values))
    expected = list(map(distance,trial))
    rng = random.Random(20261226)
    checked = 0
    for i in range(90):
        keep = sorted(rng.sample(range(1,10),3+i%7))
        pool = list(map(str,keep+[10,11,12]))
        while len(pool)>3:
            rng.shuffle(pool)
            pool.append("("+pool.pop()+","+pool.pop()+")")
        gene = "("+",".join(pool)+");"
        d = distance(gene)
        score = [0]*3
        for abc in combinations(keep,3):
            winner = partner(d,*abc)
            for j,p in enumerate(expected):
                score[j] += partner(p,*abc)==winner
            checked += 1
        c = Compact(gene,colours,len(g))
        a,b,_,inside = c.scores(10,w,colours[4])
        assert (a,b)==(score[1]-score[0],score[2]-score[0])
        assert inside==sum(int(partner(d,*abc)==partner(expected[1],*abc))-
                           int(partner(d,*abc)==partner(expected[0],*abc))
                           for abc in combinations(keep,3) if {4,5}.intersection(abc))
    print("Toy trials",90,"quartets",checked,flush=True)


def output(name,items,write):
    path = REPORT/f"99-root-{name}.tsv"
    f = io.StringIO()
    w = csv.DictWriter(f,fieldnames=items[0].keys(),delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(items)
    if write:
        with path.open("x") as dest:
            dest.write(f.getvalue())
    elif path.exists():
        assert f.getvalue()==path.read_text(),path


def by_gene(table):
    obs = defaultdict(list)
    for r in table:
        obs[r["locus"]].append(r)
    reports = []
    for j,g in enumerate((LOC/"genes.txt").read_text().splitlines()):
        block = obs[g]
        _,a,b = totals(block)
        reports.append(dict(locus=g,half=j%2,exteriors=len(block),
                            quartets=sum(r["quartets"] for r in block),
                            d40_1=a,d994_1=b,d994_40=b-a))
    return reports


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    if hasattr(os,"nice"):
        os.nice(19-os.nice(0))
    p = argparse.ArgumentParser(description=__doc__)
    archive = BASE/"data/regraft/rooting/fit1"
    p.add_argument("--directory",type=Path,default=archive if archive.is_dir() else BASE/".work/exterior/fit1")
    p.add_argument("--solution",type=Path,help="also verify projection of the labelled source Newick")
    p.add_argument("--write",action="store_true",help="create new TSVs; never overwrite")
    p.add_argument("--toy-only",action="store_true")
    a = p.parse_args()
    toy()
    if not a.toy_only:
        folder = a.directory
        summary = json.loads((folder/"summary.json").read_text())
        solution = a.solution
        if not solution and folder.resolve()==BASE/".work/exterior/fit1":
            solution = BASE/".work/robust/fit1/solution.nwk"
        colours,weights = verify_reference(folder,summary,solution)
        obs = observe(folder,summary,colours,weights)
        report = aggregate(folder,summary,obs)
        output("observations",obs,a.write)
        output("exteriors",report,a.write)
        output("genes",by_gene(obs),a.write)
