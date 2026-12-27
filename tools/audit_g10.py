"""Reconstruct G10 using numerical gene trees, counts and accession IDs only."""
from collections import Counter,defaultdict
import argparse
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
from math import fsum
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_registered import DATA,GEN,PEERS,Tree,read,keys,aliases,normalize,join,projected,single

ROOT = DATA.parent
DIR = DATA/"inference"
SCORES = DIR/"scores"
WORK = ROOT/".work/audit-g10"
ENDS = {"guided":34,"average":44,"nj":36}
N = 20475
OUTER = 20485
SAMPLE = ("i10-n31425","i10-n32830","i10-n29304")
RECORD = struct.Struct("<4H3Q")

# Each three-colour triple A,B,C has a unique median vertex. A fourth
# unmarked tip pairs with the colour on its own arm of that vertex.
# Only vertices on paths to marked leaves need to be traversed.
MEDIAN = r"""
#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>
#include <cstdint>
using namespace std;
using Cell=array<uint64_t,3>;
using Mark=array<int,3>;
struct V {
    int parent=0,k=0,n=0;
    int children[3]={};
    Mark below{};
    bool active=false;
};
struct Graph {
    vector<V> v;
    int tip[20486]={};
    explicit Graph(const string &s){
        v.reserve(40972);
        v.emplace_back();
        int p=0;
        for(size_t i=0;i<s.size();i++){
            if(s[i]==',' || s[i]==';')continue;
            if(s[i]==')'){
                assert(v[p].k==(p==1?3:2));
                v[v[p].parent].n+=v[p].n;
                p=v[p].parent;
                continue;
            }
            int x=v.size();
            v.emplace_back();v[x].parent=p;
            assert(v[p].k<3);
            v[p].children[v[p].k++]=x;
            if(s[i]=='('){p=x;continue;}
            int t=0;
            while(i<s.size() && s[i]>='0' && s[i]<='9')t=t*10+s[i++]-'0';
            i--;
            assert(t>0 && t<=20485 && !tip[t]);
            tip[t]=x;
            v[x].n=1;
            v[p].n++;
        }
        assert(!p);
    }

    Mark total{};
    Cell hist{};
    void visit(int x){
        auto &z=v[x];
        if(!z.active || !z.k)return;
        int a[3][4]={};
        for(int i=0;i<z.k;i++){
            int y=z.children[i];
            if(v[y].active)visit(y);
            a[i][3]=v[y].n;
            for(int j=0;j<3;j++){
                z.below[j]+=v[y].below[j];
                a[i][j]=v[y].below[j];
                a[i][3]-=a[i][j];
            }
        }
        if(z.k==2){
            a[2][3]=v[1].n-z.n;
            for(int j=0;j<3;j++){
                a[2][j]=total[j]-z.below[j];
                a[2][3]-=a[2][j];
            }
        }
        for(int i=0;i<3;i++)if(a[i][3]){
            auto l=a[(i+1)%3],r=a[(i+2)%3];
            for(int j=0;j<3;j++)if(a[i][j]){
                int s=(j+1)%3,t=(j+2)%3;
                hist[2-j]+=uint64_t(a[i][3])*a[i][j]*(l[s]*r[t]+l[t]*r[s]);
            }
        }
    }

    void query(const array<vector<int>,3>& groups,vector<int>& active){
        active.clear();total={};hist={};
        for(int j=0;j<3;j++)for(int t:groups[j])if(int y=tip[t]){
            ++total[j];v[y].below[j]=1;
            while(y && !v[y].active){
                v[y].active=true;
                active.push_back(y);
                y=v[y].parent;
            }
        }
        uint16_t n[4] = {uint16_t(total[0]),uint16_t(total[1]),uint16_t(total[2]),
                          uint16_t(v[1].n-total[0]-total[1]-total[2])};
        uint64_t m=uint64_t(n[0])*n[1]*n[2]*n[3];
        if(m)visit(1);
        assert(hist[0]+hist[1]+hist[2]==m);
        cout.write(reinterpret_cast<char*>(n),8);
        cout.write(reinterpret_cast<char*>(hist.data()),24);
        for(int y:active){v[y].active=false;v[y].below={};}
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int n;cin>>n;
    vector<array<vector<int>,3>> groups(n);
    for(auto &g:groups)for(auto &arm:g){
        int size;cin>>size;
        arm.resize(size);for(auto &t:arm)cin>>t;
    }
    string tree;
    vector<int> active;
    while(cin>>tree){
        Graph g(tree);
        for(auto &query:groups)g.query(query,active);
    }
    assert(cin.eof() && cout.good());
}
"""


def rows(path):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as f:
        yield from csv.DictReader(f,delimiter="\t")


def endpoints(path):
    """Collect clusters and ordered neighbouring sides in independent preorder."""
    tokens = re.findall(r"x\d+|[()]",path.read_text())
    stack = []
    index = -3  # artificial root, then first non-artificial root
    groups = {}
    seen = set()
    for token in tokens:
        if token=="(":
            index += 1
            stack.append([index])
            continue
        if token==")":
            i,x,y = stack.pop()
            a,b = x[0],y[0]
            assert min(a)<min(b) and a.isdisjoint(b)
            for node,sister in ((x,b),(y,a)):
                if len(node)>1 and len(node[0])<N and max(node[0])<=N:
                    assert max(sister)<=N
                    groups[node[0]] = (node[1],node[2],node[3],sister)
            out = (a|b,i,a,b)
            if not stack:
                assert len(out[0])==OUTER and b=={20476}
                break
        else:
            tip = int(token[1:])
            assert 1<=tip<=OUTER and tip not in seen
            seen.add(tip)
            out = (frozenset({tip}),)
        stack[-1].append(out)
    assert len(groups)==N-2
    return groups


def candidate(tree):
    children = defaultdict(list)
    for k,p in tree.parent.items():
        children[p].append(k)
    groups = {}
    for k in reversed(tree.order):
        if k in tree.tip:
            groups[k] = frozenset({int(tree.tip[k][4:])})
        else:
            a,b = children[k]
            groups[k] = groups[a]|groups[b]
    assert groups[tree.root]==set(range(1,N+1))
    out = {}
    for k in tree.parent:
        if k in tree.tip or k==tree.root:
            continue
        a,b = children[k]
        c, = (x for x in children[tree.parent[k]] if x!=k)
        out[k] = tuple(groups[v] for v in (a,b,c))
    return out


def fingerprint(arms):
    parts = bytearray(3*2560)
    for i,arm in enumerate(arms):
        for t in arm:
            parts[2560*i+(t-1)//8] |= 1<<((t-1)%8)
    return sha256(parts).hexdigest()


def starts(base):
    records = iter(rows(SCORES/"starts.tsv.gz"))
    trials = defaultdict(dict)
    queries = dict.fromkeys(base.values())
    for name,end in ENDS.items():
        target = endpoints(DIR/f"search-{name}"/f"step-{end:04d}.nwk")
        kinds = Counter()
        for k,arms in base.items():
            r = next(records)
            assert r["start"]==name and r["node"]==k
            lookup = target.get(arms[0]|arms[1])
            if lookup is None:
                assert all(not v for x,v in r.items() if x not in ("start","node"))
                kinds["absent"] += 1
                continue
            edge,*sides = lookup
            sides = tuple(sides)
            assert edge==int(r["edge"]),(name,k,edge,r["edge"])
            assert fingerprint(sides)==r["arms_sha256"]
            assert int(r["same_arms"])==(sides==arms)
            kinds["identical" if sides==arms else "changed"] += 1
            queries[sides] = None
            trials[k][name] = (r,sides if sides!=arms else arms)
        print(name,kinds,flush=True)
    assert next(records,None) is None
    initial = {}
    for name in ENDS:
        mapping = endpoints(DIR/f"search-{name}"/"step-0000.nwk")
        for k in SAMPLE:
            a,b,_ = base[k]
            edge,*sides = mapping[a|b]
            initial[k,name] = (edge,tuple(sides))
    return trials,queries,initial


def recount(queries,tmp):
    assert sys.byteorder=="little"
    src = tmp/"median.cpp"
    src.write_text(MEDIAN)
    subprocess.run(["c++","-std=c++17","-O3",src,"-o",tmp/"median"],check=True)
    with (tmp/"input").open("w") as f:
        print(len(queries),file=f)
        for arms in queries:
            for group in arms:
                print(len(group),*group,file=f)
        with gzip.open(DATA/"loci/topologies.tsv.gz","rt") as g:
            next(g)
            for name,line in zip((DATA/"loci/genes.txt").read_text().splitlines(),g,strict=True):
                i,t = line.split()
                assert i==name
                print(t,file=f)
    with (tmp/"input").open("rb") as f:
        result = subprocess.run([tmp/"median"],stdin=f,stdout=subprocess.PIPE,check=True).stdout
    stride = 32*len(queries)
    assert len(result)==353*stride
    for i,arms in enumerate(queries):
        queries[arms] = b"".join(result[j:j+32] for j in range(32*i,len(result),stride))
    print("recounted",len(queries),"distinct neighbourhoods",flush=True)


def majority(parts):
    """Exact gate via integer enclosures, worst deletion removes a maximum."""
    scale = 1<<48
    if not parts:
        return "", ""
    rounded = [(num*scale)//den for num,den in parts]
    size = len(rounded)
    def test(m,low,omit):
        if not m:
            return ""
        if 2*low>m*scale:
            return "1"
        if 2*(low+m)<=m*scale:
            return "0"
        exact = [Fraction(a,b) for a,b in parts]
        return str(int(2*(sum(exact)-(max(exact) if omit else 0))>m))
    s = sum(rounded)
    return test(size,s,False),test(size-1,s-max(rounded),True)


def summarize(values):
    pieces,marks = [],[]
    assert len(values)==353
    for a,b,c,d,x,y,z in values:
        w = a*b*c*d
        assert min(a,b,c,d,x,y,z)>=0 and x+y+z==w
        if w:
            pieces.append((x,w))
        marks.append("." if not w else "1" if x==w else "2" if y==w else "3" if z==w else "*")
    marks = "".join(marks)
    n = len(pieces)
    strong,robust = majority(pieces)
    q = [a/b for a,b in pieces]
    result = dict(decisive=str(n),ab=str(marks.count("1")),
                  strict_mean=strong,strict_after_any_one=robust)
    result["gcf"] = marks.count("1")/n if n else None
    result["q_ab"] = fsum(q)/n if n else None
    result["min_without_one"] = (fsum(q)-max(q))/(n-1) if n>1 else None
    result["pooled_q_ab"] = sum(a for a,b in pieces)/sum(b for a,b in pieces) if n else None
    return result,marks


def compare(report,row):
    for k,v in report.items():
        if isinstance(v,float):
            assert abs(float(row[k])-v)<=2e-15,(k,row[k],v)
        else:
            assert row[k]==(v or ""),(k,row[k],v)


def omissions(base):
    path = DIR/"omissions"
    trials = list(rows(path/"searches.tsv"))
    tests = {r["test"]:i for i,r in enumerate(trials)}
    loci = (DATA/"loci/genes.txt").read_text().splitlines()
    assert list(tests)==["complete",*["omit."+g for g in loci],"keep.half.0","keep.half.1",
                         *[f"omit.tenth.{j}" for j in range(10)]]
    assert len(tests)==len(trials)==366
    splits = single(read(path/"branches.tsv.gz","node","cluster"))
    assert splits.keys()==base.keys() and len(set(splits.values()))==len(splits)
    updates = {k:bytearray(b"F"*366) for k in base}
    changed = [0]*366
    tallies = [Counter() for _ in trials]
    seen = set()
    for row in rows(path/"deviations.tsv.gz"):
        i = tests[row["test"]]
        k = row["node"]
        idx = row["cluster"]
        assert (i,idx) not in seen
        seen.add((i,idx))
        changed[i] += 1
        n,total = int(row["uses"]),int(trials[i]["solutions"])
        assert 0<=n<=total and n!=(total if int(row["in_full"]) else 0)
        if k:
            assert splits[k]==idx and row["in_full"]=="1" and n<total
            flag = "C" if n else "-"
            updates[k][i] = ord(flag)
            tallies[i][flag] += 1
    for i,r in enumerate(trials):
        assert int(r["split_changes"])==changed[i]
        assert int(r["conditional"])==tallies[i]["C"] and int(r["absent"])==tallies[i]["-"]
        assert int(r["forced"])==len(base)-sum(tallies[i].values())
        assert int(r["optimum"])-int(r["full_solution"])==int(r["gain"])>=0
    forced = set()
    for row in rows(path/"branches.tsv.gz"):
        k = row["node"]
        all_tests = updates[k].decode()
        assert all_tests=="F"+row["loo"]+row["halves"]+row["tenths"]
        assert len(row["loo"])==353 and len(row["halves"])==2 and len(row["tenths"])==10
        assert [row["loo"].count(s) for s in "FC-"]==[int(row[s]) for s in ("forced","conditional","absent")]
        assert row["halves"].count("F")==int(row["forced_in_halves"])
        assert row["tenths"].count("F")==int(row["forced_in_tenths"])
        if all_tests[1:354]=="F"*353:
            forced.add(k)
    print("Forced in all individual omissions",len(forced),"deviation rows",len(seen),flush=True)
    return forced


def decisions(base,trials,queries,forced):
    outcome = {}
    details = {}
    fitted = rows(SCORES/"evidence.tsv.gz")
    counts = rows(SCORES/"quartets.tsv.gz")
    for k,r,line in zip(base,fitted,counts,strict=True):
        assert k==r["node"]==line["node"] and r["genes"]=="353"
        values = [tuple(map(int,u.split(","))) for u in line["ordered_counts"].split(";")]
        result,marks = summarize(values)
        assert r["states"]==marks
        compare(result,r)
        data = b"".join(RECORD.pack(*u) for u in values)
        digest = sha256(data).hexdigest()
        assert queries[base[k]]==data,k
        stable = 0
        details[k] = []
        for name,(row,sides) in trials[k].items():
            if base[k]==sides:
                tested = result
                assert row["cells_sha256"]==digest
            else:
                raw = queries[sides]
                assert sha256(raw).hexdigest()==row["cells_sha256"]
                tested,_ = summarize(list(RECORD.iter_unpack(raw)))
            compare(tested,row)
            stable += tested["strict_after_any_one"]=="1"
            if k in SAMPLE:
                details[k].append((name,row["edge"],row["same_arms"],row["decisive"],
                                   row["min_without_one"],row["cells_sha256"][:12]))
        if len(marks)-marks.count(".")<2:
            label = "no_leave_one_test"
        elif result["strict_mean"]!="1":
            label = "no_majority"
        elif result["strict_after_any_one"]!="1":
            label = "one_locus_sensitive"
        elif len(trials[k])<3:
            label = "start_sensitive"
        elif stable<3:
            label = "neighbour_sensitive"
        elif k not in forced:
            label = "global_omission_sensitive"
        else:
            label = "candidate"
        outcome[k] = label
    print("Gates",Counter(outcome.values()),flush=True)
    for k in SAMPLE:
        print(k,"arms",list(map(len,base[k])),details[k],flush=True)
    return outcome


def links(t):
    archive,codes = aliases()
    def normalized(s):
        path = (DATA/"kew4" if s=="kew4" else GEN)/(s+"_samples.tsv.gz")
        return normalize(keys(s,path),s,path,archive,codes)
    focal = normalized("kew4")
    assert set(focal)==set(t.samples)
    states = {}
    materials = {}
    for s in PEERS:
        right = Tree(GEN/(s+".tsv.gz"))
        other = normalized(s)
        assert set(right.samples)==set(other)
        pairs,full = join(focal,other)
        for x,y in pairs.items():
            common = sorted(focal[x]&other[y])
            kind, = {u.split(":")[0] for u in common}
            materials[s,x] = (y,kind,",".join(common),int(x in full))
        states[s] = projected(t,right,pairs)
        print(s,"links",len(pairs),"identical",len(full),"projections",Counter(states[s].values()))
    return states,materials


def verify(t,outcome,compare):
    states,materials = links(t)
    tbm = single(read(DATA/"reference/registry4.tsv.gz","sample","id"))
    assert set(tbm)==set(t.samples) and len(set(tbm.values()))==N
    ids,labels,keep = {},{},set()
    for k in t.parent:
        if k in t.tip:
            ids[k] = tbm[t.tip[k]]
            labels[k] = "sample"
            keep.add(k)
            continue
        lo,hi,n = t.bounds[k]
        entries = sorted(tbm[v] for v in t.samples[lo:hi+1])
        assert len(entries)==n
        ids[k] = "tbc"+sha256("\0".join(entries).encode()).hexdigest()[:20]
        if k==t.root:
            labels[k] = "root"
            keep.add(k)
            continue
        projected_status = {s.get(k) for s in states.values()}
        if outcome[k]!="candidate":
            labels[k] = outcome[k]
        elif "conflict" in projected_status:
            labels[k] = "identifier_conflict"
        else:
            labels[k] = "retained_shared" if "shared" in projected_status else "retained_local"
            keep.add(k)
    assert len(set(ids.values()))==len(t.parent)
    expected = []
    for k,p in t.parent.items():
        if k in keep:
            while p and p not in keep:
                p = t.parent[p]
            expected.append((ids[k],ids[p] if p else "",ids[k] if k in t.tip else "",k))
    assert list(read(DIR/"hierarchy.tsv.gz","id","parent","sample","source"))==expected
    print("Hierarchy rows verified",len(expected),"all identifiers",len(ids),"decisions",Counter(labels.values()))
    if compare:
        novel = single(read(compare/"novel.tsv","fitted","id"))
        for k in SAMPLE:
            assert k in keep and ids[k]==novel[k]
        assert set(novel)<=keep and all(ids[k]==u for k,u in novel.items())
        # Only derived decision fields, not taxonomic projections.
        checked = set()
        for row in rows(compare/"branches.tsv"):
            k = row["node"]
            assert k not in checked and row["id"]==ids[k]
            checked.add(k)
            assert row["parent"]==t.parent[k] and int(row["sample_count"])==t.bounds[k][2]
            assert int(row["retained"])==(k in keep) and row["decision"]==labels[k]
            assert row["local_gate"]==outcome.get(k,"")
            for s in PEERS:
                assert row[s]==states[s].get(k,"unassessed")
            assert int(row["conflict"])==any(row[s]=="conflict" for s in PEERS)
        assert checked==set(ids)
        for row in rows(compare/"material-links.tsv"):
            assert materials.pop((row["study"],row["sample"]))==(
                row["peer"],row["kind"],row["identifiers"],int(row["same_set"]))
        assert not materials
        print("Decision and registration tables verified",len(checked),"novel table ID check",len(novel))


def main(compare):
    tree = Tree(SCORES/"candidate.tsv.gz")
    base = candidate(tree)
    assert len(base)==20473
    trials,queries,initial = starts(base)
    print("distinct scored neighbourhoods",len(queries),flush=True)
    for index,arms in initial.values():
        queries[arms] = None
    WORK.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=WORK) as folder:
        recount(queries,Path(folder))
    for (k,name),(idx,arms) in initial.items():
        summary,_ = summarize(list(RECORD.iter_unpack(queries[arms])))
        print("initial diagnostic",k,name,idx,list(map(len,arms)),
              summary["decisive"],summary["min_without_one"],"endpoint sizes",
              list(map(len,trials[k][name][1])),flush=True)
    gates = decisions(base,trials,queries,omissions(base))
    del trials,queries
    verify(tree,gates,compare)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Do not disable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare",type=Path,nargs="?",const=ROOT/"build/angiosperms/inferred")
    main(p.parse_args().compare)
