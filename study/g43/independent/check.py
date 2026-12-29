"""G43 independent split projection. Does not use distances, votes or the main tree parser."""

import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_input import Design, HOME as BASE
from tibo.early_decisions import source
from tibo.published_panels import numerical
from tibo.systematics import dump, ensure, rows

PANELS=("z24-contracted","z24-loci","z24-raw","z24-retained")
# L R e C D, represented by bits 1, 2, 4, 8, 16 respectively.
QUARTETS=((4,1,8,16),(4,2,8,16),(1,2,4,8),(1,2,4,16),(1,2,8,16))
TOKEN=re.compile(rb"[0-9]+|[(),;]")


def quartet(splits,side):
    """A two-leaf side survives on a quartet iff neither of its leaves was deleted."""
    first,x,y,z=side
    options={a for a in (x,y,z) if (first|a) in splits or sum(side)-first-a in splits}
    ensure(len(options)<=1,"contradictory four-leaf splits")
    return "ABC"[(x,y,z).index(next(iter(options)))] if options else "U"


def encode(splits):
    ensure(len(splits)<=2 and all(k.bit_count()==2 and 0<k<32 for k in splits)
           and sum(splits).bit_count()==2*len(splits),"incompatible projected pairs")
    return "".join(quartet(splits,q) for q in QUARTETS)


def index(raw,exteriors):
    """Read numeric leaf IDs and propagate only D-counts upwards, in closing order."""
    parent=[]
    below=[]
    stack=[]
    arity=[]
    leaves={}
    offset=0
    previous=b""
    for m in TOKEN.finditer(raw):
        ensure(m.start()==offset,"unexpected numerical token")
        offset=m.end()
        t=m.group()
        if t==b"(" or 48<=t[0]<=57:
            ensure(previous in (b"",b"(",b","),"adjacent subtrees")
            k=len(parent)
            if stack: arity[stack[-1]]+=1
            parent.append(stack[-1] if stack else -1)
            arity.append(0)
            if t==b"(":
                stack.append(k)
                below.append([0]*len(exteriors))
            else:
                u=int(t)
                ensure(u>0 and stack and u not in leaves,"ambiguous numbered tip")
                leaves[u]=k
                counts=[int(u in d) for d in exteriors]
                below.append(counts)
                a=below[stack[-1]]
                for j,x in enumerate(counts):
                    a[j]+=x
        elif t==b")":
            ensure(stack and previous not in (b"(",b","),"empty subtree")
            k=stack.pop()
            ensure(arity[k]>=2,"unary subtree")
            if stack:
                a=below[stack[-1]]
                for j,x in enumerate(below[k]):
                    a[j]+=x
        elif t==b",":
            ensure(stack and previous not in (b"(",b","),"empty daughter")
        else:
            ensure(not stack and offset==len(raw) and previous==b")","misplaced end")
        previous=t
    ensure(offset==len(raw) and previous==b";" and parent and parent.count(-1)==1,"forest")
    return parent,below,leaves


def projected(tree,tips,column):
    """Bucket all D by the first vertex shared with a path of the four fixed leaves."""
    parent,below,leaves=tree
    marked=defaultdict(int)
    sizes={}
    ensure(len(tips)==4 and len(set(tips))==4,"fixed leaves must be distinct")
    for i,x in enumerate(tips):
        v=leaves[x]
        ensure(below[v][column]==0,"unregistered overlap")
        while v!=-1:
            marked[v]|=1<<i
            sizes[v]=below[v][column]
            v=parent[v]
    for k in marked:
        if k:
            sizes[parent[k]]-=below[k][column]
    ensure(all(x>=0 for x in sizes.values()) and sum(sizes.values())==below[0][column],"residual D")
    result=Counter()
    for branch,mass in sizes.items():
        if not mass:
            continue
        up=set()
        v=branch
        while v!=-1:
            up.add(v)
            v=parent[v]
        pairs=set()
        for k,mask in marked.items():
            side=mask|(16 if k in up else 0)
            if side.bit_count() in (2,3):
                pairs.add(side if side.bit_count()==2 else 31^side)
        result[encode(pairs)]+=mass
    return result


def counts(path):
    d=Design()
    req=sorted((r["node"],r["block"]) for r in rows(source(BASE/"results","conflicts.tsv"))
               if r["policy"]=="split" and r["layer"]=="working" and r["node"]==r["other_node"]
               and r["block"]==r["other_block"] and r["action"]!=r["other_action"])
    ensure(len(set(req))==len(req)==3,"G40 direct selection")
    selected=[]
    ext=[]
    for node,b in req:
        arms=d.arms(node,"z24-loci")
        ext.append(set(d.registered["nuclear"].values()).difference(*arms))
        units={u:d.samples[u]["nuclear"][1] for u in sorted(d.blocks[b])}
        ensure(all(t not in ext[-1] and not any(t in arm for arm in arms) for t in units.values()),"e overlap")
        selected.append((node,arms,units))
    ensure(sum(len(a[2]) for a in selected)==6,"G40 conflict material")
    data=Counter()
    for panel in PANELS:
        for pos,(_,raw) in enumerate(numerical(path,panel)):
            tree=index(raw,ext)
            _,below,tips=tree
            for j,(node,arms,units) in enumerate(selected):
                l,r,c=([v for v in vs if v in tips] for vs in arms)
                for u,e in units.items():
                    if e not in tips:
                        continue
                    totals=Counter()
                    for a,b,f in product(l,r,c):
                        totals.update(projected(tree,(a,b,e,f),j))
                    ensure(sum(totals.values())==len(l)*len(r)*len(c)*below[0][j],"five-leaf denominator")
                    for pattern,n in totals.items():
                        data[panel,node,u,pos,pattern]=n
        print(panel,sum(n for k,n in data.items() if k[0]==panel),flush=True)
    return data


def body(data):
    return ("panel\tnode\tunit\tposition\tpattern\tcount\n"+"".join(
        "\t".join(map(str,(*k,n)))+"\n" for k,n in sorted(data.items()))).encode("ascii")


def run(trees=None,export=None,primary=None):
    name=primary or HERE.parent/"counts/patterns.tsv.gz"
    if trees:
        data=counts(trees)
        raw=body(data)
        if export:
            with export.open("xb") as f:
                f.write(raw)
    else:
        ensure(not export,"source panels required for recount")
        raw=gzip.decompress(name.read_bytes())
    meta={"sha256":sha256(raw).hexdigest(),"rows":raw.count(b"\n")-1,
          "selections":sum(int(s.rsplit(b"\t",1)[1]) for s in raw.splitlines()[1:])}
    print(dump(meta))
    if not export:
        ensure(dump(meta)==(HERE/"summary.json").read_text() and raw==gzip.decompress(name.read_bytes()),
               "independent pattern disagreement")
    return meta


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path,help="independently project the four panels")
    p.add_argument("--export",type=Path,help="produce a fresh TSV before comparing")
    p.add_argument("--primary",type=Path)
    a=p.parse_args()
    run(a.trees,a.export,a.primary)
