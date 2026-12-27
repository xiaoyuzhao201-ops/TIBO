"""Read-only audits of the internode matrix and tree joins, using local topology only."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import random
import re
import struct
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
LOC = ROOT / "data/loci"
MATRIX = ROOT / ".raw/TIBO-distance/all.bin"
DIGEST = "6f3cab744015e4bf0fb7e8d81268311f606f996190000e84c3e3415f13186b3c"
N = 20485
SEED = 20261226


def codes(text, guide=False):
    """Encode the list of child indices from root to each tip with two bits per step."""
    assert text.startswith("(") and text.endswith(";") and text.count(";")==1
    path,child = 1,0
    tips = {}
    tokens = re.findall(r"x?[0-9]+|[(),;]",text)
    assert "".join(tokens)==text
    pending = True
    for token in tokens[1:]:
        assert path or token==";"
        if token=="(":
            assert pending
            path = (path<<2)+child
            child = 0
        elif token==",":
            assert not pending
            child += 1
            pending = True
        elif token==")":
            assert not pending and path
            assert child==(1 if guide or path>1 else 2)
            child = path & 3
            path >>= 2
        elif token==";":
            assert path==0
        else:
            assert pending and token.startswith("x")==guide
            k = int(token[int(guide):])
            assert 1<=k<=N and k not in tips
            tips[k] = (path<<2)+child
            pending = False
    assert path==0
    return tips


def length(x,y):
    # Remove the longer suffix, then count both tails starting at the
    # highest differing 2-bit digit. Subtract one from the edge length.
    delta = x.bit_length()-y.bit_length()
    if delta>0:
        x >>= delta
    else:
        y >>= -delta
    return abs(delta)//2 + 2*(((x^y).bit_length()+1)//2)-1


def matrix_check(path):
    assert path.stat().st_size==2*N*(N-1)
    # A random cycle gives N distinct pairs, with every terminal seen twice.
    order = list(range(1,N+1))
    random.Random(SEED).shuffle(order)
    sample = {tuple(sorted((a,b))):0 for a,b in zip(order,order[1:]+order[:1])}
    assert len(sample)==N
    masks = [0]*(N+1)
    names = (LOC/"genes.txt").read_text().splitlines()
    assert len(names)==len(set(names))==353
    csv.field_size_limit(1024*1024)
    with gzip.open(LOC/"topologies.tsv.gz","rt") as f:
        rows = csv.DictReader(f,delimiter="\t")
        for i,(locus,row) in enumerate(zip(names,rows,strict=True)):
            assert row["locus"]==locus
            tips = codes(row["tree"])
            for tip in tips:
                masks[tip] |= 1<<i
            for a,b in sample:
                if a in tips and b in tips:
                    sample[a,b] += length(tips[a],tips[b])
    assert all(masks[1:])
    print("Encoded paths",len(names),"genes",len(sample),"pairs",flush=True)
    checksum = sha256()
    samples = [[] for _ in masks]
    for (a,b),value in sample.items():
        samples[b].append((a,value))
    total,missing,sample_total,sample_sum = 0,0,0,0
    missing_pairs = []
    with path.open("rb") as f:
        for b in range(2,N+1):
            raw = f.read(4*(b-1))
            checksum.update(raw)
            cells = struct.unpack(f"<{b-1}I",raw)
            right = masks[b]
            for a,v in enumerate(cells,1):
                c = (masks[a]&right).bit_count()
                if v&511!=c or v>>9<c or (not c and v):
                    raise AssertionError((a,b,c,v))
                if not c:
                    missing_pairs.append((a,b))
                    missing += 1
                total += c
            for a,value in samples[b]:
                assert cells[a-1]>>9==value,(a,b,value,cells[a-1])
                sample_total += cells[a-1]&511
                sample_sum += value
    assert checksum.hexdigest()==DIGEST
    print("Matrix",N*(N-1)//2,"observations",total,"missing",missing,
          "first missing",missing_pairs[:3],"sample observations",sample_total,
          "sample path sum",sample_sum,"SHA256",checksum.hexdigest())


def tiny(ids,rng):
    """Construct a random unrooted tree with an explicit undirected graph."""
    graph = {i:[] for i in ids}
    active = [(i,str(i+1)) for i in ids]
    rng.shuffle(active)
    vertex = 0
    while len(active)>1:
        vertex -= 1
        group = [active.pop(rng.randrange(len(active))) for _ in range(3 if len(active)==3 else 2)]
        graph[vertex] = [k for k,s in group]
        for k,s in group:
            graph[k].append(vertex)
        active.append((vertex,"("+",".join(s for k,s in group)+")"))
    tree = active[0][1]+";"
    tips = codes(tree)
    paths = {}
    for source in ids:
        visit = [(source,None,0)]
        for x,parent,hops in visit:
            if x>source:
                paths[source,x] = hops-1
                assert length(tips[source+1],tips[x+1])==hops-1
            visit.extend((y,x,hops+1) for y in graph[x] if y!=parent)
    assert len(paths)==len(ids)*(len(ids)-1)//2
    return tree,paths


def pair(i,j):
    return (i,j) if i<j else (j,i)


def bridge(n,obs,k):
    out = obs.copy()
    for i,j in combinations(range(n),2):
        if (i,j) in obs:
            continue
        values = sorted(obs[pair(i,z)]+obs[pair(j,z)] for z in range(n)
                        if pair(i,z) in obs and pair(j,z) in obs)
        if not values:
            return None
        out[i,j] = values[min(k,len(values))-1]
    return out


def replay(n,d,f,method,stderr,tree):
    """Check every logged merge using both binary64 and fresh rational scores."""
    nj = method=="nj"
    hist = Counter()
    names = {i:"x"+str(i+1) for i in range(n)}
    w = dict.fromkeys(names,1)
    # Binary64 replay follows the published operation order but visits all pairs.
    # Python 3.12+ sum(float) can use a compensated accumulator.
    sums = dict.fromkeys(names,0.)
    for i in names:
        for j in names:
            if i!=j:
                sums[i] += f[pair(i,j)]
    trace = re.findall(r"^join (\d+) (\d+)$",stderr,re.M)
    assert len(trace)==n-2
    for step,(x,y) in enumerate(trace,n):
        a,b = int(x),int(y)
        assert a<b and a in names and b in names
        m = len(names)
        pairs = list(combinations(names,2))
        exact = {i:sum(d[pair(i,j)] for j in names if i!=j) for i in names}
        scores = {(i,j):(m-2)*d[i,j]-exact[i]-exact[j] if nj else d[i,j] for i,j in pairs}
        fp = {(i,j):(m-2)*f[i,j]-sums[j]-sums[i] if nj else f[i,j] for i,j in pairs}
        pick = min(pairs,key=lambda p:(fp[p],p))
        assert pick==(a,b),(step,pick,(a,b),fp[pick],fp[a,b])
        low = min(scores.values())
        winners = [p for p in pairs if scores[p]==low]
        if len(winners)>1 and len({fp[p] for p in winners})>1:
            hist["exact_tie_split_by_float"] += 1
        if (a,b) not in winners:
            assert float(scores[a,b]-low)<1e-10,(step,winners,a,b)
            hist["near_nonminimum"] += 1
        elif len(winners)==1:
            hist["unique"] += 1
        elif (a,b)!=winners[0]:
            hist["tie_other"] += 1
        else:
            hist["tie_first"] += 1
        names[step] = "("+names.pop(a)+","+names.pop(b)+")"
        w[step] = w[a]+w[b]
        sums[step] = 0.
        for z in names:
            if z==step:
                continue
            i,j = pair(z,a),pair(z,b)
            # Recompute the rational reference without relying on incremental sums.
            d[z,step] = ((d[i]+d[j]-d[a,b])/2 if nj else
                         (w[a]*d[i]+w[b]*d[j])/w[step])
            v = ((f[i]+f[j]-f[a,b])/2 if nj else
                 (w[a]*f[i]+w[b]*f[j])/w[step])
            f[z,step] = v
            sums[z] += v-f[i]-f[j]
            sums[step] += v
    assert tree=="("+",".join(names.values())+");"
    return hist


def case(n,sets,rng,dist,join,k,stats,summary):
    packed = Counter()
    trees = []
    for ids in sets:
        tree,paths = tiny(ids,rng)
        trees.append(tree)
        for p,value in paths.items():
            packed[p] += (value<<9)+1
    raw = b"".join(struct.pack("<I",packed[j,i]) for i in range(n) for j in range(i))
    result = subprocess.run([dist,str(n)],input=("\n".join(trees)+"\n").encode(),
                            capture_output=True,check=True)
    assert result.stdout==raw
    summary.update(cases=1,genes=len(trees),cells=len(raw)//4,
                   paths=sum(v&511 for v in packed.values()),
                   missing=len(raw)//4-len(packed))
    obs = {p:Fraction(v>>9,v&511) for p,v in packed.items()}
    for method in ("nj","average"):
        run = subprocess.run([join,str(n),method,str(k)],input=raw,capture_output=True)
        d = bridge(n,obs,k)
        if d is None:
            assert run.returncode and b"no observed bridge" in run.stderr
            stats[method]["rejected"] += 1
            continue
        f = bridge(n,{p:float(v) for p,v in obs.items()},k)
        assert run.returncode==0,run.stderr
        tree = run.stdout.decode().strip()
        assert set(codes(tree,True))==set(range(1,n+1))
        stats[method].update(replay(n,d,f,method,run.stderr.decode(),tree))
        stats[method]["completed"] += 1


def checks(binaries=None):
    with tempfile.TemporaryDirectory() as tmp:
        dist,join = Path(tmp)/"internode",Path(tmp)/"join"
        if binaries:
            dist,join = binaries/"internode",binaries/"join"
        for program,source in (() if binaries else ((dist,"internode"),(join,"join_internodes"))):
            subprocess.run(["c++","-std=c++17","-O2","-ffp-contract=off",TOOLS/(source+".cpp"),
                            "-o",program],check=True)
        rng = random.Random(SEED)
        stats = {"nj":Counter(),"average":Counter()}
        summary = Counter()
        def test(n,sets,k):
            case(n,sets,rng,dist,join,k,stats,summary)
        test(3,[range(3)]*511,1)
        test(7,[(0,1,2),(2,3,4),(4,5,6)],1)
        test(50,[range(50)],1)
        for trial in range(48):
            n = rng.randint(5,16)
            k = (1,2,4,100)[trial%4]
            sets = []
            if trial%3:
                # A shared hub guarantees a bridge; most other tips are sparse.
                for i in range(1,n):
                    sets.append((0,i,1+i%(n-1)))
            else:
                sets.append(range(n))
            for _ in range(rng.randrange(1,10)):
                sets.append(rng.sample(range(n),rng.randint(3,n-1)))
            test(n,sets,k)
        print("Path tests",dict(summary))
        for method,h in stats.items():
            print(method,dict(h))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix",type=Path,nargs="?",const=MATRIX)
    p.add_argument("--guide",type=Path,nargs="?",const=ROOT/".work/astral/start-nj.tre")
    p.add_argument("--binaries",type=Path,help="use local internode and join binaries in this directory")
    args = p.parse_args()
    checks(args.binaries)
    if args.guide:
        data = args.guide.read_bytes()
        assert set(codes(data.decode().strip(),True))==set(range(1,N+1))
        print("Binary guide",N,"tips",sha256(data).hexdigest())
    if args.matrix:
        matrix_check(args.matrix)
