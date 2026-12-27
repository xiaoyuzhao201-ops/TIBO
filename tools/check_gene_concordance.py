"""Independent Kew 4.0 gCF reconstruction using preorder intervals of unrooted splits."""
import argparse
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
LOC = DATA / "loci"
RAW = ROOT / ".raw/Kew-4.0-gene"
REFERENCE = ROOT / ".work/pristine/kew/treeoflife.4.0.tree"
# A nonempty interval fits in 16 bits per endpoint for these trees.
EMPTY = (0, 65536, -1)
TOKEN = re.compile(rb"([(),;])([^(),;]*)")


def rows(path):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt",encoding="utf-8-sig",newline="") as stream:
        yield from csv.DictReader(stream,delimiter="\t")


def parse(text, *, binary=False):
    """Read unquoted Kew Newick, discarding internal labels and all lengths."""
    text = text.strip()
    assert text.startswith(b"(") and text.endswith(b";") and text.count(b";")==1
    assert not any(c in text for c in (b"'",b'"',b"[",b"]"))
    tips, stack, spans = [], [], []
    waiting = True
    for token in TOKEN.finditer(text):
        marker, detail = token.groups()
        if marker==b";":
            assert not stack and not waiting
            break
        if marker==b")":
            assert not waiting and stack
            start, n = stack.pop()
            assert n>=2
            if binary:
                assert n==(2 if stack else 3)
            spans.append((start,len(tips)-1))
            if stack:
                stack[-1][1] += 1
            continue
        if marker==b"(":
            assert waiting
            stack.append([len(tips),0])
        else:
            assert not waiting and stack
        label = detail.partition(b":")[0].strip()
        waiting = not label
        if label:
            tips.append(label)
            stack[-1][1] += 1
    assert spans[-1]==(0,len(tips)-1) and len(set(tips))==len(tips)
    return tips,spans


def merge(x,y):
    if not x[0]:
        return y
    if not y[0]:
        return x
    return x[0]+y[0], min(x[1],y[1]), max(x[2],y[2])


def display(x,y,other1,other2,splits):
    # Orient toward the side excluding the first gene leaf. A complement
    # of a clade containing that leaf is a suffix in DFS order.
    if x[1]==0 or y[1]==0:
        x,y = other1,other2
    start = min(x[1],y[1])
    end = max(x[2],y[2])
    return end-start+1==x[0]+y[0] and (start,end) in splits


class Reference:
    def __init__(self):
        table = list(rows(DATA/"kew4/kew4.tsv.gz"))
        ids = {r["id"]:i for i,r in enumerate(table)}
        assert len(ids)==len(table)==40949
        children = [[] for _ in table]
        self.nodes = []
        self.leaf = {}
        self.labels = {}
        for i,r in enumerate(table):
            if r["parent"]:
                p = ids[r["parent"]]
                assert p<i
                children[p].append(i)
            else:
                assert i==0
            if r["sample"]:
                self.leaf[r["sample"]] = i
            elif i:
                self.nodes.append(r["id"])
        self.size = len(table)
        self.children = [(i,*v) for i,v in enumerate(children) if v]
        self.tests = []
        self.parent = [None]*len(table)
        self.sibling = [None]*len(table)
        for i,a,b in self.children:
            self.parent[a]=self.parent[b]=i
            self.sibling[a],self.sibling[b]=b,a
        for i,a,b in self.children[1:]:
            self.tests.append((a,b,self.sibling[i],self.parent[i]))
        assert len(self.nodes)==len(self.tests)==20473
        assert len(self.leaf)==20475

    def load_labels(self,reference):
        tips,spans = parse(reference.read_bytes())
        assert len(tips)==20485
        samples = list(rows(DATA/"kew4/kew4_samples.tsv.gz"))
        assert tips[10:]==[r["label"].encode() for r in samples]
        self.labels = {r["label"].encode():self.leaf[r["sample"]] for r in samples}
        self.labels.update({k:self.size+i for i,k in enumerate(tips[:10])})
        assert len(self.labels)==len(tips)
        # Verify the complete ordered ingroup topology as well as its labels.
        projected = [None]*self.size
        for i,label in enumerate(tips[10:],10):
            projected[self.labels[label]] = (i,i)
        for p,a,b in reversed(self.children):
            assert projected[a][1]+1==projected[b][0]
            projected[p] = (projected[a][0],projected[b][1])
        assert (0,9) in spans
        assert {projected[p] for p,_,_ in self.children}=={(l,r) for l,r in spans if l>=10}

    def classify(self,tips,spans):
        n = len(tips)
        assert 3<=n<=20485 and n==len(set(tips))
        splits = {(l,r) if l else (r+1,n-1) for l,r in spans if 2<=r-l+1<=n-2}
        down = [EMPTY]*self.size
        up = [EMPTY]*self.size
        for pos,k in enumerate(tips):
            if k>=self.size:
                up[0] = merge(up[0],(1,pos,pos))
            else:
                down[k] = (1,pos,pos)
        for p,a,b in reversed(self.children):
            down[p] = merge(down[a],down[b])
        assert down[0][0]+up[0][0]==n
        for p,a,b in self.children:
            up[a] = merge(up[p],down[b])
            up[b] = merge(up[p],down[a])
        result = bytearray(len(self.tests))
        for i,(a,b,c,d) in enumerate(self.tests):
            x,y,z,t = down[a],down[b],down[c],up[d]
            if not (x[0] and y[0] and z[0] and t[0]):
                continue
            if display(x,y,z,t,splits):
                result[i]=1
            elif display(x,z,y,t,splits):
                result[i]=2
            elif display(y,z,x,t,splits):
                result[i]=3
            else:
                result[i]=4
        return result



def topology_check(raw, compact):
    """Check all splits in raw against compact, even under reorientation."""
    tips,spans = raw
    order,clades = compact
    n = len(tips)
    assert len(order)==n and set(tips)==set(order)
    assert len(spans)==len(clades)==n-2  # Kew binary trees with trifurcating root
    positions = {k:i for i,k in enumerate(order)}
    expected = {(l,r) if l else (r+1,n-1) for l,r in clades[:-1]}
    assert len(expected)==n-3
    # Map raw subtrees onto compact DFS ranks by postorder. For each
    # subtree also track extrema of the complement in the new order.
    ranks = [positions[k] for k in tips]
    left = [EMPTY]
    right = [EMPTY]
    for x,y in zip(ranks,reversed(ranks)):
        left.append(merge(left[-1],(1,x,x)))
        right.append(merge(right[-1],(1,y,y)))
    stack = []
    i = 0
    for start,end in spans:
        while i<=end:
            j = ranks[i]
            stack.append((1,j,j))
            i += 1
        x = stack.pop()
        while x[0]<end-start+1:
            x = merge(x,stack.pop())
        assert x[0]==end-start+1
        stack.append(x)
        if x[0]==n:
            break
        if x[1]==0:
            x = merge(left[start],right[n-1-end])
        assert x[2]-x[1]+1==x[0]
        expected.remove((x[1],x[2]))
    assert not expected and stack==[(n,0,n-1)]


def numbering(ref):
    extra = {int(r["tip"]):r["label"].encode() for r in rows(LOC/"outgroups.tsv")}
    assert list(sorted(extra))==list(range(20476,20486))
    assert [extra[i] for i in sorted(extra)]==sorted(set(extra.values()))
    if ref.labels:
        assert set(extra.values())=={k for k,v in ref.labels.items() if v>=ref.size}
    nums = {i:ref.leaf[f"k4-s{i:05}"] for i in range(1,20476)}
    for i in sorted(extra):
        nums[i] = ref.labels[extra[i]] if ref.labels else ref.size+i-20476
    return nums


def projected_trees(ref):
    csv.field_size_limit(1024*1024)
    nums = numbering(ref)
    for r in rows(LOC/"topologies.tsv.gz"):
        labels,spans = parse(r["tree"].encode(),binary=True)
        assert all(label.isdigit() for label in labels)
        assert len(spans)==len(labels)-2
        yield r["locus"], ([nums[int(t)] for t in labels],spans)


def compare(ref,columns):
    states = dict(zip(ref.nodes,zip(*columns),strict=True))
    totals = [0]*5
    minimum,maximum = len(columns),0
    majority = 0
    for row in rows(LOC/"evidence.tsv.gz"):
        node = row["node"]
        actual = bytes(states.pop(node))
        if row["states"].encode()!=actual:
            diff = [i+1 for i,(a,b) in enumerate(zip(actual,row["states"].encode(),strict=True)) if a!=b]
            raise AssertionError((node,"locus positions",diff[:10]))
        counts = [actual.count(c) for c in b".123*"]
        decisive = sum(counts[1:])
        expected = [len(actual),decisive,*counts[1:]]
        assert [int(row[k]) for k in "genes decisive ab ac bc other".split()]==expected,(node,expected)
        if decisive:
            assert abs(float(row["gcf"])-counts[1]/decisive)<=1e-15,node
        else:
            assert row["gcf"]=="",node
        totals = [x+y for x,y in zip(totals,counts)]
        minimum = min(minimum,decisive)
        maximum = max(maximum,decisive)
        majority += counts[1]*2>decisive
    assert not states
    print("Verified matrix",len(ref.nodes),"x",len(columns),"totals .123*",totals,
          "decisive",minimum,maximum,"gCF>1/2",majority)


def audit(args):
    ref = Reference()
    loci = (LOC/"genes.txt").read_text().splitlines()
    assert len(set(loci))==len(loci)==353 and all(i.isdigit() for i in loci)
    if args.raw:
        ref.load_labels(args.reference)
    if args.available:
        assert args.raw
        run = ((i,None) for i in loci if (args.raw/(i+".tree")).exists())
        manifest = {}
    else:
        run = projected_trees(ref)
        records = list(rows(LOC/"manifest.tsv"))
        assert [row["locus"] for row in records]==loci
        manifest = dict(zip(loci,records,strict=True))
    columns,seen,sizes = [],[],[]
    for locus,tree in run:
        if args.raw:
            content = (args.raw/(locus+".tree")).read_bytes()
            if manifest:
                assert sha256(content).hexdigest()==manifest[locus]["sha256"],locus
                assert len(content)==int(manifest[locus]["bytes"]),locus
            labels,spans = parse(content,binary=True)
            raw = [ref.labels[t] for t in labels],spans
            if tree:
                topology_check(raw,tree)
            tree = raw
        tips,spans = tree
        assert len(spans)==len(tips)-2,locus
        if manifest:
            ingroup = sum(t<ref.size for t in tips)
            assert [int(manifest[locus][k]) for k in ("tips","flowering","external")]==[
                len(tips),ingroup,len(tips)-ingroup],locus
        col = ref.classify(tips,spans).translate(bytes.maketrans(bytes(range(5)),b".123*"))
        if args.verbose:
            print(locus,len(tips),[col.count(k) for k in b".123*"],sha256(col).hexdigest(),flush=True)
        columns.append(col)
        seen.append(locus)
        sizes.append(len(tips))
    assert seen
    print("Loci",len(seen),"leaf records",sum(sizes),"range",min(sizes),max(sizes),
          "locus-major states SHA256",sha256(b"".join(columns)).hexdigest())
    if not args.available:
        assert seen==loci
        compare(ref,columns)
    else:
        print("Raw preview only, no comparison", [sum(c.count(s) for c in columns) for s in b".123*"])


def toy():
    """Exhaust small permutations against literal split sets."""
    from itertools import permutations
    ref = Reference.__new__(Reference)
    # Root has ((0,1),2) and 3 as children. 4 and 5 are outgroups.
    ref.size = 7
    ref.children = [(0,1,6),(1,2,5),(2,3,4)]
    ref.tests = [(2,5,6,0)]
    seen = set()
    n = 0
    for shape in ("(((0,1),2),(3,4),5);","((0,1),(2,3),4);","((0,1),2,3);","(0,1,2,3);"):
        labels,spans = parse(shape.encode())
        for tips in permutations(range(3,9),len(labels)):
            u = set(tips)
            a,b,c,d = [u & s for s in ({3,4},{5},{6},{7,8})]
            result = 0
            if a and b and c and d:
                # Recover edge sides directly as unordered literal sets.
                sides = [set(tips[l:r+1]) for l,r in spans]
                sides += [u-s for s in sides]
                result = next((i for i,s in enumerate((a|b,a|c,b|c),1) if s in sides),4)
            assert ref.classify(tips,spans)==bytes([result])
            seen.add(result)
            n += 1
    assert seen==set(range(5))
    topology_check(parse(b"(((a,b),c),(d,e),f);"),parse(b"(a,b,(c,(f,(e,d))));"))
    print("Toy comparisons",n)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O. Assertions are part of this audit.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",nargs="?",type=Path,const=RAW,help="check original gene trees too")
    p.add_argument("--reference",type=Path,default=REFERENCE)
    p.add_argument("--available",action="store_true",help="preview only downloaded raw loci, no verification")
    p.add_argument("--verbose",action="store_true",help="print per-locus counts and state digests")
    p.add_argument("--toy-only",action="store_true")
    args = p.parse_args()
    toy()
    if not args.toy_only:
        audit(args)
