"""Audit the nested split catalogues, bipartitions and eight restricted optima.

No production module is imported. Vertex weights are taken from round 8.
"""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import random
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"data/loci"
N,PIVOT = 20485,20476
HEADER = "id\ttip\ta\tb\tvalue\toptimal_subtree\tuses"
SOURCES = (("guided",34),("average",44),("nj",36))


def rows(path):
    with gzip.open(path,"rt") as f:
        assert next(f).strip()==HEADER
        for line in f:
            i,t,a,b,v,o,u = line.rstrip("\n").split("\t")
            assert bool(t)==(not a and not b)
            yield int(i),int(t or 0),int(a or -1),int(b or -1),int(v),int(o),int(u)


def roster():
    with (DATA/"manifest.tsv").open() as f:
        counts = [comb(int(r["tips"]),4) for r in csv.DictReader(f,delimiter="\t")]
    assert len(counts)==353
    return sum(counts),sha256((DATA/"topologies.tsv.gz").read_bytes()).hexdigest()


class Catalog:
    def __init__(self,folder,total):
        self.parts = []
        self.members = []
        self.uses = []
        self.parent = {}
        self.tip = {}
        self.directory = folder
        for k,t,a,b,v,o,u in rows(folder/"joint8/values.tsv.gz"):
            assert o in (0,1) and 0<=v<=2*total and u>=0
            if t:
                assert k==len(self.parts) and not v and o and 1<=t<=N and t!=PIVOT
                group = (t,)
                self.tip[t] = k
            else:
                assert 0<=a<k and 0<=b<k and a!=b
                assert self.members[a][0]<self.members[b][0]
                assert (a,b) not in self.parent
                self.parent[a,b] = k
                group = tuple(sorted(self.members[a]+self.members[b]))
            if k==len(self.parts):
                assert len(set(group))==len(group)
                if k:
                    prev = self.members[-1]
                    assert len(prev)<len(group) or (len(prev)==len(group) and prev[::-1]<group[::-1])
                self.members.append(group)
                self.parts.append([])
                self.uses.append(u)
            assert k==len(self.parts)-1 and u==self.uses[k] and self.members[k]==group
            if not t:
                self.parts[k].append((a,b,v,o))
        self.count = len(self.members)
        assert self.members[-1]==tuple(i for i in range(1,N+1) if i!=PIVOT)
        assert len(self.tip)==N-1
        self.age = [9]*self.count
        self.inputs = []

    def exhaustive(self):
        """Every true pair contains the rarest tip on exactly one side.

        Integer sums are only a necessary filter. Every bucket keeps all
        collisions and each surviving pair is checked as an exact tuple.
        """
        rng = random.Random(20261226)
        tag = [rng.getrandbits(64) for _ in range(N+1)]
        signatures = [sum(tag[v] for v in g) for g in self.members]
        buckets = defaultdict(list)
        by_leaf = [[] for _ in tag]
        for i,g in enumerate(self.members):
            buckets[signatures[i]].append(i)
            for v in g:
                by_leaf[v].append(i)
        freq = [len(x) for x in by_leaf]
        tests = found = 0
        for k,g in enumerate(self.members):
            if len(g)==1:
                continue
            x = min(g,key=freq.__getitem__)
            valid = set()
            for a in by_leaf[x]:
                if len(self.members[a])>=len(g):
                    break
                tests += 1
                for b in buckets.get(signatures[k]-signatures[a],()):
                    if tuple(sorted(self.members[a]+self.members[b]))==g:
                        valid.add((min(a,b),max(a,b)))
            actual = {(min(a,b),max(a,b)) for a,b,v,o in self.parts[k]}
            assert valid==actual and valid and len(valid)==len(self.parts[k]),k
            found += len(valid)
        print("Complement probes",tests,"valid partitions",found,flush=True)

    def trace(self,path,add,expand):
        """Read Newick directly; id lookup is exact because tuples were verified."""
        data = path.read_bytes()
        text = data.decode().strip()
        assert text.endswith(f",x{PIVOT});") and text.startswith("((")
        inner = text[1:-len(f",x{PIVOT});")]
        tokens = re.findall(r"x[1-9]\d*|[(),]",inner)
        assert "".join(tokens)==inner
        stack,used,swaps = [],set(),set()
        value = 0
        for s in tokens:
            if s in ("(",","):
                stack.append(s)
                continue
            if s==")":
                b,right = stack.pop()
                assert stack.pop()==","
                a,left = stack.pop()
                assert stack.pop()=="("
                if self.members[a][0]>self.members[b][0]:
                    a,b,left,right = b,a,right,left
                k = self.parent[a,b]
                value += next(v for u,w,v,o in self.parts[k] if (u,w)==(a,b))
                if expand:
                    # The two NNI alternatives remove one of the child's
                    # arms from the parent. Both omit the orientation tip.
                    for arm in (*left,*right):
                        other = b if arm in left else a
                        x,y = (arm,other) if self.members[arm][0]<self.members[other][0] else (other,arm)
                        swaps.add(self.parent[x,y])
                stack.append((k,(a,b)))
            else:
                k = self.tip[int(s[1:])]
                stack.append((k,()))
            assert k not in used
            used.add(k)
        assert len(stack)==1 and stack[0][0]==self.count-1 and len(used)==2*N-3
        assert value%2==0
        if expand:
            assert len(swaps)==2*(N-3) and swaps.isdisjoint(used)
        if add:
            for k in used|swaps:
                self.age[k] = min(self.age[k],add)
            self.inputs.append(dict(digest=sha256(data).hexdigest(),score=value//2,expand=expand))
        return value//2,used,swaps

    def sources(self):
        for end in (False,True):
            for name,last in SOURCES:
                p = self.directory/f"search-{name}"/f"step-{last if end else 0:04d}.nwk"
                self.trace(p,1,False)
        for r in range(1,8):
            self.trace(self.directory/f"joint{r}/solution.nwk",r+1,True)
        assert max(self.age)==8 and min(self.age)==1

    def solve(self,r,total,digest,check_early):
        from decimal import Decimal
        folder = self.directory/f"joint{r}"
        declared = json.loads((folder/"summary.json").read_text())
        assert declared["method"]=="complete-split-union-1"
        assert declared["pivot"]==PIVOT and declared["genes_sha256"]==digest
        assert (declared["total"],declared["tips"],declared["genes"])==(total,N,353)
        assert declared["inputs"]==self.inputs[:5+r]
        live = [k for k,t in enumerate(self.age) if t<=r]
        assert len(live)==declared["clusters"]==N+declared["allowed_internal"]
        best = [0]*self.count
        second = [None]*self.count
        ways = [1]*self.count
        all_trees = [1]*self.count
        edge_count = 0
        winners = [[] for _ in self.parts]
        for k in live:
            if not self.parts[k]:
                continue
            options = []
            feasible = 0
            for a,b,v,o in self.parts[k]:
                if self.age[a]<=r and self.age[b]<=r:
                    feasible += all_trees[a]*all_trees[b]
                    options.append((best[a]+best[b]+v,a,b))
            assert options,k
            edge_count += len(options)
            all_trees[k] = feasible
            maximum = best[k] = max(x for x,a,b in options)
            lower = []
            for x,a,b in options:
                if x<maximum:
                    lower.append(x)
                else:
                    winners[k].append((a,b))
                    for c in (a,b):
                        if second[c] is not None:
                            lower.append(x-best[c]+second[c])
            if lower:
                second[k] = max(lower)
            ways[k] = sum(ways[a]*ways[b] for a,b in winners[k])
        assert edge_count==declared["tripartitions"]
        assert best[-1]==declared["score"]*2 and str(ways[-1])==declared["ties"]
        assert 0<=second[-1]<best[-1]<=2*total and second[-1]%2==0
        assert all(d["score"]*2<=best[-1] for d in declared["inputs"])
        trace,used,extra = self.trace(folder/"solution.nwk",None,r==8)
        assert trace*2==best[-1] and all(self.age[k]<=r for k in used)
        if r==8:
            assert all(self.age[k]<=r for k in extra)
        # Count optimal full trees that reach each group. Within any such
        # group the optimal choices have proportions ways[a]*ways[b]/ways[k].
        use = [0]*self.count
        use[-1] = ways[-1]
        for k in reversed(live):
            for a,b in winners[k]:
                n,residue = divmod(use[k]*ways[a]*ways[b],ways[k])
                assert not residue
                use[a] += n
                use[b] += n
        assert sum(use)==ways[-1]*(2*N-3)
        assert use.count(ways[-1])-N==declared["forced"]
        if ways[-1]==1:
            assert used=={k for k in live if use[k]}
        if r==8:
            assert use==self.uses
            for k,opts in enumerate(self.parts):
                for a,b,v,o in opts:
                    assert o==int((a,b) in winners[k])
        if r==8 and ways[-1]==1:
            self.runner_up(used,best,winners,ways,second[-1])
        earlier = folder/"values.tsv.gz"
        physical = r==8 or (check_early and earlier.exists())
        if physical and r!=8:
            self.check_earlier(earlier,live,best,use,r)
        quantity = Decimal(all_trees[-1])
        print(f"{r} clusters={len(live)} partitions={edge_count} score={trace} "
              f"ties={ways[-1]} gap={trace-second[-1]//2} trees={quantity:.10E} "
              f"digits={quantity.adjusted()+1} physical={physical}",flush=True)

    def runner_up(self,used,best,winners,ways,runner):
        # A runner-up first differs at exactly one parent on the unique best
        # tree. A second independent strict loss could always be undone.
        loss = best[-1]-runner
        matches = []
        for k in used:
            for a,b,v,o in self.parts[k]:
                deficit = best[k]-best[a]-best[b]-v
                if deficit:
                    assert deficit>=loss
                    if deficit==loss:
                        matches.append((k,a,b))
        assert matches
        count = sum(ways[a]*ways[b] for k,a,b in matches)
        k,a,b = min(matches)
        seen = set()
        todo = [self.count-1]
        score = 0
        while todo:
            i = todo.pop()
            assert i not in seen
            seen.add(i)
            if self.parts[i]:
                x,y = (a,b) if i==k else winners[i][0]
                score += next(v for u,w,v,o in self.parts[i] if (u,w)==(x,y))
                todo.extend([x,y])
        assert len(seen)==2*N-3 and score==runner
        self.change = (self.members[k],self.members[next(iter(used-seen))],
                       self.members[next(iter(seen-used))],loss//2)
        assert len(used-seen)==1 and count==1
        def sample(indices):
            return [(j,len(self.members[j]),self.members[j][:12]) for j in sorted(indices)[:3]]
        print("Runner count",count,"score",score//2,"at",k,"changes",len(used-seen),
              "lost",sample(used-seen),"added",sample(seen-used),flush=True)

    def check_earlier(self,path,live,best,use,r):
        seq = iter(rows(path))
        for i,k in enumerate(live):
            if not self.parts[k]:
                assert next(seq)==(i,self.members[k][0],-1,-1,0,1,use[k])
                continue
            for a,b,v,o in self.parts[k]:
                if self.age[a]>r or self.age[b]>r:
                    continue
                j,t,x,y,value,flag,u = next(seq)
                assert j==i and not t and 0<=x<i and 0<=y<i
                assert (live[x],live[y],value)==(a,b,v)
                assert u==use[k] and flag==int(best[k]==v+best[a]+best[b])
        assert next(seq,None) is None


def median_check(change):
    """Count only quartets affected by the one observed runner-up NNI.

    For three marked leaves every other leaf is on exactly one of the
    three arms from their median. Its partner among the marks is the
    mark on that arm. A split side not containing that partner is the
    corresponding cherry on the four-leaf restriction.
    """
    tips,first,second,gap = change
    assert len(tips)==3 and set(first)|set(second)==set(tips)
    tags = {str(x):1<<j for j,x in enumerate(tips)}
    a, = set(tips)-set(first)
    b, = set(tips)-set(second)
    c, = set(tips)-{a,b}
    genes = []
    with gzip.open(DATA/"topologies.tsv.gz","rt") as f:
        next(f)
        for line in f:
            locus,s = line.split()
            if any(t not in s for t in tags):
                continue
            n = s.count(",")+1
            stack = []
            arms = {1:1,2:1,4:1}
            for tok in re.findall(r"[()]|[0-9]+",s):
                if tok=="(":
                    stack.append([0,0])
                    continue
                if tok==")":
                    mask,size = stack.pop()
                    if not stack:
                        assert (mask,size)==(7,n)
                        break
                    if mask in arms:
                        arms[mask] = max(size,arms[mask])
                    elif 7-mask in arms:
                        arms[7-mask] = max(n-size,arms[7-mask])
                else:
                    mask,size = tags.get(tok,0),1
                stack[-1][0] |= mask
                stack[-1][1] += size
            assert sum(arms.values())==n and not stack
            genes.append((locus,*(arms[tags[str(t)]]-1 for t in (a,b,c))))
    totals = [sum(x[i] for x in genes) for i in (1,2,3)]
    deltas = {g:x-y for g,x,y,z in genes}
    assert sum(deltas.values())==gap and len(genes)==len(deltas)
    print("Median check",tips,"genes",len(genes),"quartets",totals,
          "positive/zero/negative",sum(x>0 for x in deltas.values()),
          sum(x==0 for x in deltas.values()),sum(x<0 for x in deltas.values()),
          "reversal on removal",sum(x>gap for x in deltas.values()),
          "tie on removal",sum(x==gap for x in deltas.values()),
          "largest",max(deltas.items(),key=lambda p:p[1]),
          "smallest",min(deltas.items(),key=lambda p:p[1]),flush=True)


    return deltas


def check_losses(folder,deltas,gap):
    genes = (DATA/"genes.txt").read_text().splitlines()
    with gzip.open(folder/"scores/candidate.tsv.gz","rt") as f:
        roster = {x["id"]:x for x in csv.DictReader(f,delimiter="\t")}
    for parent,expected in (("i10-n38528",{"k4-s19712","k4-s19713"}),
                            ("i10-n38527",{"i10-n38528","k4-s19714"})):
        assert {x["sample"] or x["id"] for x in roster.values() if x["parent"]==parent}==expected
    with gzip.open(folder/"omissions/branches.tsv.gz","rt") as f:
        branch = next(r for r in csv.DictReader(f,delimiter="\t") if r["node"]=="i10-n38528")
    assert branch["cluster"]=="36296"
    with (folder/"omissions/searches.tsv").open() as f:
        tests = {r["test"]:r for r in csv.DictReader(f,delimiter="\t")}
    lost = {"omit."+g for g in genes if deltas.get(g,0)>gap}
    assert all(deltas.get(g,0)!=gap for g in genes)
    assert branch["loo"]=="".join("-" if "omit."+g in lost else "F" for g in genes)
    assert (int(branch["forced"]),int(branch["conditional"]),int(branch["absent"]))==(
        len(genes)-len(lost),0,len(lost))
    removed,swapped = set(),set()
    with gzip.open(folder/"omissions/deviations.tsv.gz","rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            key = row["test"]
            if not re.fullmatch(r"omit[.]\d+",key):
                continue
            if row["cluster"]=="36296":
                assert row["node"]=="i10-n38528" and int(row["uses"])==0
                removed.add(key)
            if row["cluster"]=="36299":
                assert row["uses"]==tests[key]["solutions"]
                swapped.add(key)
            assert row["cluster"] not in ("36298","46469")
    assert removed==swapped==lost
    for g in genes:
        r = tests["omit."+g]
        gain = int(r["optimum"])-int(r["full_solution"])
        assert gain==int(r["gain"]) and gain>=max(0,deltas.get(g,0)-gap)
    print("i10-n38528: leave-one-out statuses and replacement split verified",len(lost))


def audit(directory,check_early,margin):
    total,digest = roster()
    space = Catalog(directory,total)
    space.exhaustive()
    space.sources()
    print("Additions",[space.age.count(i) for i in range(1,9)],flush=True)
    for r in range(1,9):
        space.solve(r,total,digest,check_early)
    if margin:
        deltas = median_check(space.change)
        if (directory/"omissions/branches.tsv.gz").is_file():
            check_losses(directory,deltas,space.change[-1])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions must remain enabled.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,default=ROOT/".work/astral")
    p.add_argument("--final-only",action="store_true",
                   help="ignore any physical weight tables for rounds 1..7; always recompute all rounds")
    p.add_argument("--margin",action="store_true",help="recount the final runner-up difference from raw numbered gene topologies")
    args = p.parse_args()
    audit(args.directory,not args.final_only,args.margin)
