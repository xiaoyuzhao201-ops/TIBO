"""Independent quartet audit. Only the system under test imports topology_search."""
import argparse
from collections import Counter
from contextlib import redirect_stdout
import csv
import gzip
import io
from itertools import combinations,product
import json
from math import comb
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT/".work/audit-agree"
REAL = ROOT/".work/astral/search-guided"
sys.path.insert(0,str(ROOT/"tools"))
sys.dont_write_bytecode = True
import topology_search as subject

# Sum discordance instead of concordance. A disagreement has one common
# leaf between the two duplicated arms, for each of four vertex pairs.
DISCORD = r"""
#include <iostream>
#include <array>
#include <vector>
#include <cassert>
#include <cstdint>
using namespace std;
using Triple=array<int,3>;
int main(){
    int n;
    while(cin>>n){
        assert(3<=n && n<=6278);
        vector<int> perm(n);
        for(auto &i:perm)cin>>i;
        vector<Triple> ref(n-2),gene(n-2),prefix(n+1);
        for(auto *t:{&ref,&gene})for(auto &v:*t)for(auto &i:v)cin>>i;
        assert(cin);
        uint64_t conflict=0;
        for(auto [lo,mid,hi]:ref){
            for(int i=0;i<n;i++){
                prefix[i+1]=prefix[i];
                int k=perm[i];
                prefix[i+1][k<lo || k>=hi ? 2 : int(k>=mid)]++;
            }
            for(auto [l,m,h]:gene){
                int x[3][3];
                for(int i=0;i<3;i++){
                    x[i][0]=prefix[m][i]-prefix[l][i];
                    x[i][1]=prefix[h][i]-prefix[m][i];
                    x[i][2]=prefix[n][i]-x[i][0]-x[i][1];
                }
                for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(x[i][j]){
                    int r=(i+1)%3,s=(i+2)%3,u=(j+1)%3,v=(j+2)%3;
                    conflict+=uint64_t(x[i][j])*(
                        uint64_t(x[i][u])*(x[r][j]*x[s][v]+x[s][j]*x[r][v])
                       +uint64_t(x[i][v])*(x[r][j]*x[s][u]+x[s][j]*x[r][u]));
                }
            }
        }
        assert(conflict%4==0);
        cout<<conflict/4<<endl;
    }
}
"""


def parse(text):
    stack = []
    for token in re.findall(r"\d+|[()]",text):
        if token=="(":
            stack.append([])
        elif token==")":
            node = tuple(stack.pop())
            if not stack:
                return node
            stack[-1].append(node)
        else:
            stack[-1].append(int(token))
    raise ValueError("missing tree")


def vertices(tree,keep=None):
    order,parts = [],[]
    def visit(key):
        if isinstance(key,int):
            if keep is None or key in keep:
                order.append(key)
            return
        cuts = [len(order)]
        for ch in key:
            visit(ch)
            if len(order)>cuts[-1]:
                cuts.append(len(order))
        if len(cuts)>=3:
            parts.append(cuts[:3])
    visit(tree)
    parts = [v for v in parts if v[2]-v[0]<len(order)]
    assert len(order)==len(set(order))==len(parts)+2
    return order,parts


def conflict_input(candidate,gene):
    axis,b = vertices(gene)
    order,a = vertices(candidate,set(axis))
    assert len(order)==len(axis)
    index = {k:i for i,k in enumerate(order)}
    return str(len(axis))+"\n"+" ".join(str(index[t]) for t in axis)+"\n"+"".join(
        f"{l} {m} {h}\n" for l,m,h in a+b)


def conflicts(binary,inputs):
    out = subprocess.run([binary],input="".join(inputs),text=True,capture_output=True,check=True)
    return list(map(int,out.stdout.split()))


def real(binary,directory,steps):
    with gzip.open(ROOT/"data/loci/topologies.tsv.gz","rt") as f:
        tree = next(line.split()[1] for line in f if line.startswith("6514\t"))
    gene = parse(tree)
    denominator = comb(6278,4)
    paths = sorted(directory.glob("step-*.tsv"))
    assert len(paths)>=2
    with (ROOT/"data/loci/manifest.tsv").open() as f:
        roster = {r["locus"]:comb(int(r["tips"]),4) for r in csv.DictReader(f,delimiter="\t")}
    assert len(roster)==353 and roster["6514"]==denominator
    if steps:
        rows = sorted(directory.glob("step-*.nwk"))
        values = []
        predicted = previous = None
        data = ("6514 "+tree+"\n").encode()
        anchor = json.loads((directory/"inputs.json").read_text())["anchor"]
        for p in rows:
            text = p.read_text()
            t = subject.Topology(subject.adjacency(text),anchor)
            result,denom,parts,local = subject.score(t,binary.parent/"agreement",data)
            bad, = conflicts(binary,[conflict_input(parse(text),gene)])
            assert (denom,result)==(denominator,denominator-bad)
            assert predicted is None or result==predicted
            saved = json.loads(p.with_suffix(".json").read_text())
            assert previous is None or saved["score"]==previous
            previous = saved["score"]+saved["gain"]
            predicted = result+sum(local[t.edges[i]][direction]-local[t.edges[i]][0]
                                   for i,direction in saved["interchanges"])
            values.append(result)
        deltas = [b-a for a,b in zip(values,values[1:])]
        print("Real trajectory",len(values),"increments",sum(x>0 for x in deltas),
              "unchanged",deltas.count(0),"decrements",sum(x<0 for x in deltas),
              "net",sum(deltas),"range",min(deltas),max(deltas),flush=True)
    for p in (paths[0],paths[-1]):
        with p.open() as f:
            rows = list(csv.DictReader(f,delimiter="\t"))
        assert len(rows)==len(roster) and {x["locus"]:int(x["total"]) for x in rows}==roster
        pooled = sum(int(x["shared"]) for x in rows)
        assert pooled==json.loads(p.with_suffix(".json").read_text())["score"]
        print("Pooled table",p.stem,pooled,"of",sum(roster.values()),flush=True)
        row = next(x for x in rows if x["locus"]=="6514")
        nwk = parse(p.with_suffix(".nwk").read_text())
        bad, = conflicts(binary,[conflict_input(nwk,gene)])
        print(p.stem,"6514",denominator,"discord",bad,"shared",denominator-bad,flush=True)
        assert (int(row["total"]),int(row["shared"]))==(denominator,denominator-bad)


def build(folder):
    src = folder/"conflict.cpp"
    src.write_text(DISCORD)
    for path in [src,ROOT/"tools/agreement.cpp"]:
        subprocess.run(["c++","-std=c++17","-O3",path,"-o",folder/path.stem],check=True)


def render(t,prefix=""):
    if isinstance(t,int):
        return prefix+str(t)
    return "("+",".join(render(s,prefix) for s in t)+")"


def leaves(tree):
    if isinstance(tree,int):
        return frozenset([tree])
    return frozenset().union(*(leaves(x) for x in tree))


def full(values):
    """Each unordered rooted bifurcation once, minimum tip on the left."""
    a,*rest = sorted(values)
    if not rest:
        yield a
        return
    for i in range(len(rest)):
        for tail in combinations(rest,i):
            for x in full({a,*tail}):
                for y in full(set(rest)-set(tail)):
                    yield (x,y)


def arms(tree):
    crown,anchor = tree
    all_tips = leaves(tree)
    def walk(parent,path):
        for index,key in enumerate(parent):
            if isinstance(key,int):
                continue
            a,b = map(leaves,key)
            c = leaves(parent[1-index])
            d = all_tips-a-b-c
            assert min(a)<min(b) and anchor in d
            edge = path+(index,)
            yield edge,(a,b,c,d)
            yield from walk(key,edge)
    return dict(walk(crown,()))


def distances(t):
    # Every edge contributes one iff exactly one endpoint lies below it.
    tips = leaves(t)
    edges = []
    def split(v):
        if not isinstance(v,int):
            for sub in v:
                edges.append(leaves(sub))
                split(sub)
    split(t)
    return {(i,j):sum((i in e)!=(j in e) for e in edges) for i in tips for j in tips if i!=j}


def four(d,a,b,c,u):
    values = [d[a,b]+d[c,u],d[a,c]+d[b,u],d[b,c]+d[a,u]]
    assert sorted(values)[0]<sorted(values)[1]==max(values)
    return values.index(min(values))


def calls(t):
    d = distances(t)
    return {q:four(d,*q) for q in combinations(sorted(leaves(t)),4)}


def cell(groups,gene,d):
    parts = [x&gene for x in groups]
    hist = Counter(four(d,*q) for q in product(*parts))
    return (*map(len,parts),hist[0],hist[1],hist[2])


def panel(genes):
    return "".join(f"{101+i}\t{render(g)};\n" for i,g in enumerate(genes)).encode()


def all_batches(edges,used=frozenset()):
    if not edges:
        yield []
        return
    e,*rest = edges
    yield from all_batches(rest,used)
    if e not in used and e[:-1] not in used:
        for more in all_batches(rest,used|{e,e[:-1]}):
            for k in (1,2):
                yield [(e,k),*more]


def evaluate(t,genes,binary,folder,stats,inputs,answers):
    start = render(t,"x")+";"
    candidate = subject.Topology(subject.adjacency(start),t[1])
    assert parse(candidate.newick())==t
    e = arms(t)
    ids = dict(zip(e,candidate.edges,strict=True))
    current = calls(t)
    counts = Counter()
    parts,expected = [],[]
    for i,g in enumerate(genes):
        truth = calls(g)
        counts.update(truth.items())
        shared = sum(current[q]==v for q,v in truth.items())
        parts.append((101+i,shared,len(truth)))
        inputs.append(conflict_input(t,g))
        answers.append(len(truth)-shared)
        d = distances(g)
        expected.extend(cell(x,leaves(g),d) for x in e.values())
    stats.update(cases=1,trees=len(genes),quartets=sum(counts.values()),cells=len(expected))
    total = sum(x for _,x,_ in parts)
    table = {}
    for i,k in enumerate(e):
        col = expected[i::len(e)]
        table[ids[k]] = (*[sum(c[j] for c in col) for j in (4,5,6)],
                          sum(all(c[:4]) for c in col))
    data = panel(genes)
    assert subject.score(candidate,binary,data,"both")== (total,sum(counts.values()),parts,table)
    assert subject.score(candidate,binary,data,"nni")== (0,0,[],table)
    assert subject.score(candidate,binary,data,"global")== (total,sum(counts.values()),parts,{})
    path = folder/"cells"
    subject.score(candidate,binary,data,cells=path)
    assert list(struct.iter_unpack("<4H3Q",path.read_bytes()))==expected
    path.unlink()
    optimum = 0
    for batch in all_batches(list(e)):
        moves = [(ids[k],option) for k,option in batch]
        predicted = sum(table[k][option]-table[k][0] for k,option in moves)
        optimum = max(predicted,optimum)
        if not batch:
            continue
        new = parse(candidate.changed(moves).newick())
        selected = dict(batch)
        wanted = {((a|b),(a|c),(b|c))[selected.get(k,0)] for k,(a,b,c,d) in e.items()}
        assert {a|b for a,b,c,d in arms(new).values()}==wanted
        observed = sum(counts[item] for item in calls(new).items())
        assert observed-total==predicted
        stats["batch_"+str(len(batch))] += 1
    chosen,best,possible = candidate.select(table)
    assert best==optimum and possible==sum(max(y,z)>x for x,y,z,n in table.values())
    assert all(table[k][option]>table[k][0] for k,option in chosen)
    assert sum(counts[item] for item in calls(parse(candidate.changed(chosen).newick())).items())==total+best


def tiny(binary,folder):
    inputs,answers,stats = [],[],Counter()
    for n in (4,5,6):
        trees = list(full(range(1,n)))
        panel_all = [(*t,n) for t in trees]
        assert len(trees)=={4:3,5:15,6:105}[n]
        # All fully observed gene topologies plus sparse, asymmetric votes.
        for i,t in enumerate(trees):
            extra = [panel_all[i//2],(1,2,3)]
            if n>=5:
                extra += [((1,3),4,n),((1,2),3,4)]
            evaluate((t,n),panel_all+extra,binary,folder,stats,inputs,answers)
    for n in (7,8,9,10):
        for anchor in (1,n//2,n):
            pool = [k for k in range(1,n+1) if k!=anchor]
            v = pool[-1]
            for k in reversed(pool[:-1]):
                v = (k,v)
            genes = [(*v,anchor)]
            for j in range(3):
                a,b = pool[j:j+2]
                genes += [((a,anchor),b,pool[-1])]*(j+1)
            evaluate((v,anchor),genes,binary,folder,stats,inputs,answers)
    assert conflicts(folder/"conflict",inputs)==answers
    print("Exhaustive",dict(stats),flush=True)


def walk(folder,binary):
    # Fully tied quartet, and a deliberately distant target with sparse perturbations.
    for n in (4,9,10):
        if n==4:
            genes = [(*v,4) for v in full([1,2,3])]
        else:
            target = list(range(2,n,2))+list(range(1,n,2))
            head = target.pop()
            for i in target:
                head = (i,head)
            genes = [(*head,n)]*4+[((n,1),3,4),(2,4,5),((2,n),3,1)]
        data = panel(genes)
        weights = Counter()
        for gene in genes:
            weights.update(calls(gene).items())
        v = n-1
        for i in range(n-2,0,-1):
            v = (i,v)
        start = folder/f"start-{n}"
        start.write_text(render((v,n),"x")+";")
        direct,continued = folder/f"direct-{n}",folder/f"resume-{n}"
        with redirect_stdout(io.StringIO()):
            subject.search(start,n,data,binary,direct,100,1)
            try:
                subject.search(start,n,data,binary,continued,0,3)
            except ValueError as exc:
                assert "search limit" in str(exc)
            subject.search(start,n,data,binary,continued,100,3)
        records = sorted(continued.glob("step-*.json"))
        assert len(records)==len(list(direct.glob("step-*.json")))
        first,prior,required = None,None,None
        for it,p in enumerate(records):
            row = json.loads(p.read_text())
            t = parse(p.with_suffix(".nwk").read_text())
            counterpart = json.loads((direct/p.name).read_text())
            assert {**row,"checked":True}==counterpart
            assert (direct/p.with_suffix(".nwk").name).read_text()==p.with_suffix(".nwk").read_text()
            got = sum(weights[q] for q in calls(t).items())
            if first is None:
                first = got
            assert row["score"]==got and (prior is None or prior==got)
            e = arms(t)
            if required:
                assert {a|b for a,b,c,d in e.values()}==required
            gains = {}
            for key,(a,b,c,d) in e.items():
                freq = [0,0,0]
                for g in genes:
                    x = cell((a,b,c,d),leaves(g),distances(g))
                    for j in range(3):
                        freq[j] += x[4+j]
                gains[key] = [x-freq[0] for x in freq]
            optimum = max(sum(gains[k][q] for k,q in batch) for batch in all_batches(list(e)))
            assert row["improvable"]==sum(max(g)>0 for g in gains.values())
            assert row["tied"]==sum(max(g[1:])==0 for g in gains.values())
            chosen = {list(e)[k]:option for k,option in row["interchanges"]}
            assert len(chosen)==row["moves"] and all(gains[k][q]>0 for k,q in chosen.items())
            assert len({u for k in chosen for u in (k,k[:-1])})==2*len(chosen)
            assert row["gain"]==optimum==sum(gains[k][q] for k,q in chosen.items())
            assert row["checked"]==(it%3==0 or not chosen)
            required = {((a|b),(a|c),(b|c))[chosen.get(k,0)] for k,(a,b,c,d) in e.items()}
            prior = got+optimum
        assert not optimum
        print("Trajectory",n,"steps",len(records)-1,"score",first,"to",prior,
              "of",sum(weights.values()),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--real",type=Path,nargs="?",const=REAL)
    p.add_argument("--all-steps",action="store_true")
    args = p.parse_args()
    WORK.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        tempfile.tempdir = tmp
        folder = Path(tmp)
        build(folder)
        tiny(folder/"agreement",folder)
        walk(folder,folder/"agreement")
        if args.real or args.all_steps:
            real(folder/"conflict",args.real or REAL,args.all_steps)
