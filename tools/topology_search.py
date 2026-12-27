"""Search by exact unrooted quartet agreement, without reading any reference tree by default.

The input candidate can be any binary topology on x1..xN, including a guide
estimated directly from the same published gene trees. An arbitrary pendant
edge sets the traversal direction, without constraining biological rooting.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA,ensure,check_file

GENES=DATA/"loci/topologies.tsv.gz"
TOKEN=re.compile(r"x[1-9][0-9]*|[(),;]")


def adjacency(text):
    """Read a strict binary tree, suppressing its possible artificial root."""
    text=text.strip()
    ensure(text.startswith("(") and text.endswith(";"),"expected a Newick tree")
    adj={}
    path=[]
    k=0
    pos=0
    need=True
    for m in TOKEN.finditer(text):
        ensure(m.start()==pos,"unexpected Newick content")
        pos=m.end()
        token=m[0]
        if need:
            if token=="(":
                k-=1
                key=k
            else:
                ensure(token.startswith("x"),"expected a tip")
                key=int(token[1:])
            ensure(key not in adj,"duplicate tip")
            adj[key]=[]
            if path:
                adj[key].append(path[-1])
                adj[path[-1]].append(key)
            if key<0:
                path.append(key)
            else:
                need=False
        elif token==",":
            ensure(path,"unexpected comma")
            need=True
        elif token==")":
            ensure(path,"extra closing parenthesis")
            path.pop()
        else:
            ensure(token==";" and not path and pos==len(text),"bad terminator")
    ensure(pos==len(text) and not path and not need,"incomplete topology")
    if len(adj[-1])==2:
        a,b=adj.pop(-1)
        adj[a].remove(-1)
        adj[b].remove(-1)
        adj[a].append(b)
        adj[b].append(a)
    ensure(all(len(v)==(3 if x<0 else 1) for x,v in adj.items()),"expecting a binary unrooted tree")
    ensure(len(adj)>=6,"at least four tips")
    n=(len(adj)+2)//2
    ensure({x for x in adj if x>0}==set(range(1,n+1)),"non-contiguous tip roster")
    return adj


class Topology:
    def __init__(self,adj,anchor):
        self.adj=adj
        self.n=(len(adj)+2)//2
        self.anchor=anchor
        ensure(1<=anchor<=self.n,"invalid orientation terminal")
        self.root,=adj[anchor]
        parent={self.root:anchor}
        children={}
        pre=[]
        stack=[self.root]
        while stack:
            i=stack.pop()
            pre.append(i)
            subtree=children[i]=[x for x in adj[i] if x!=parent[i]]
            for x in subtree:
                ensure(x not in parent and x!=anchor,"cycle")
                parent[x]=i
                stack.append(x)
        ensure(len(pre)==2*self.n-3,"unreachable vertex")
        minimum={}
        for i in reversed(pre):
            if children[i]:
                children[i].sort(key=minimum.__getitem__)
                minimum[i]=minimum[children[i][0]]
            else:
                minimum[i]=i
        self.children=children
        self.parent=parent
        self.pre=[]
        self.edges=[]
        self.tips=[]
        self.spec=[]
        index={anchor:0}
        stack=[self.root]
        while stack:
            i=stack.pop()
            if i<0:
                if i!=self.root:
                    self.edges.append(i)
            else:
                self.tips.append(i)
            self.pre.append(i)
            self.spec.append((index[parent[i]],max(0,i)))
            index[i]=len(self.pre)
            stack.extend(reversed(children[i]))
        ensure(len(self.edges)==self.n-3,"wrong number of internal edges")

    def orient(self,node):
        a,b=self.children[node]
        p=self.parent[node]
        c,=[x for x in self.children[p] if x!=node]
        return a,b,c,p

    def newick(self):
        text={}
        for v in reversed(self.pre):
            text[v]="("+",".join(text.pop(ch) for ch in self.children[v])+")" if v<0 else "x"+str(v)
        return f"({text[self.root]},x{self.anchor});"

    def encode(self):
        return (f"{self.n} {len(self.spec)}\n"+"".join(f"{p} {k}\n" for p,k in self.spec)).encode()

    def changed(self,moves):
        adj={x:list(y) for x,y in self.adj.items()}
        touched=set()
        for k,option in moves:
            a,b,c,p=self.orient(k)
            ensure(option in (1,2) and touched.isdisjoint((k,p)),"moves must form a matching")
            touched.update((k,p))
            u=b if option==1 else a
            for x,y,z in [(k,u,c),(p,c,u),(u,k,p),(c,p,k)]:
                adj[x][adj[x].index(y)]=z
        return Topology(adj,self.anchor)

    def select(self,table):
        """Maximum total strict increase over matchings of internal edges."""
        choice={}
        gains={}
        for k,(x,y,z,n) in table.items():
            if max(y,z)>x:
                gains[k]=max(y,z)-x
                choice[k]=1 if y>=z else 2
        best={}
        blocked={}
        take={}
        for p in reversed(self.pre):
            blocked[p]=best[p]=sum(best[x] for x in self.children[p])
            for k in self.children[p]:
                if k not in gains:
                    continue
                value=blocked[p]-best[k]+blocked[k]+gains[k]
                if value>best[p]:
                    best[p]=value
                    take[p]=k
        moves=[]
        engaged=set()
        for p in self.pre:
            if p not in engaged and p in take:
                k=take[p]
                moves.append((k,choice[k]))
                engaged.add(k)
        ensure(sum(gains[k] for k,_ in moves)==best[self.root],"inconsistent matching")
        return moves,best[self.root],len(gains)


def score(tree,binary,genes,mode="both",cells=None):
    with TemporaryDirectory() as tmp:
        spec=Path(tmp)/"input"
        with spec.open("wb") as f:
            f.write(tree.encode())
            f.write(genes)
        with spec.open("rb") as f:
            if cells:
                with cells.open("xb") as out:
                    subprocess.run([str(binary),"cells"],stdin=f,stdout=out,check=True)
                return
            lines=subprocess.run([str(binary),mode],stdin=f,stdout=subprocess.PIPE,check=True).stdout.decode().splitlines()
    header=next(i for i,x in enumerate(lines) if x.startswith("TOTAL\t"))
    n,total,all_count=map(int,lines[header].split("\t")[1:])
    per_gene=[tuple(map(int,l.split("\t"))) for l in lines[:header]]
    if mode!="nni":
        ensure(len(per_gene)==n and sum(x[1] for x in per_gene)==total and sum(x[2] for x in per_gene)==all_count,
               "overall score does not equal sum of gene scores")
    table={}
    if mode!="global":
        table=dict(zip(tree.edges,[tuple(map(int,l.split("\t"))) for l in lines[header+1:]],strict=True))
    return total,all_count,per_gene,table


def read_genes(file):
    with gzip.open(file,"rb") as f:
        ensure(f.readline()==b"locus\ttree\n","unexpected gene table")
        return f.read()


def write(path,text):
    with path.open("x",encoding="ascii",newline="") as f:
        f.write(text)


def search(start,anchor,genes,binary,folder,limit,full_every):
    """Check every predicted score change on the next global scan."""
    folder.mkdir(exist_ok=True)
    base=Topology(adjacency(start.read_text()),anchor)
    signature=dict(initial=check_file(start),anchor=anchor,genes=sha256(genes).hexdigest(),
                   algorithm="positive-nni-matching-1",global_every=full_every)
    manifest=folder/"inputs.json"
    if manifest.exists():
        ensure(json.loads(manifest.read_text())==signature,"different checkpoint inputs")
    else:
        write(manifest,json.dumps(signature,indent=2)+"\n")
    tree=base
    expected=None
    for iteration in range(limit+1):
        root=folder/f"step-{iteration:04d}"
        checkpoint=root.with_suffix(".json")
        nwk=root.with_suffix(".nwk")
        if checkpoint.exists():
            info=json.loads(checkpoint.read_text())
            ensure(info["topology"]==check_file(nwk) and (expected is None or expected==info["score"]),
                   "inconsistent saved score")
            if not info["gain"]:
                print("already stationary",iteration,info["score"])
                return
            tree=Topology(adjacency(nwk.read_text()),anchor)
            moves=[(tree.edges[idx],choice) for idx,choice in info["interchanges"]]
            tree=tree.changed(moves)
            expected=info["score"]+info["gain"]
            continue
        complete=iteration%full_every==0
        total,all_count,parts,table=score(tree,binary,genes,"both" if complete else "nni")
        moves,gain,improvable=tree.select(table)
        if not complete and not gain:
            total,all_count,parts,_=score(tree,binary,genes,"global")
            complete=True
        if complete:
            ensure(expected is None or total==expected,"predicted global score increment failed")
        else:
            total=expected
        equal=sum(1 for x,y,z,n in table.values() if max(y,z)==x)
        if nwk.exists():
            ensure(nwk.read_text().strip()==tree.newick(),"partial checkpoint differs")
        else:
            write(nwk,tree.newick()+"\n")
        rank={v:i for i,v in enumerate(tree.edges)}
        info=dict(iteration=iteration,topology=check_file(nwk),score=total,checked=complete,
                  improvable=improvable,tied=equal,gain=gain,moves=len(moves),
                  interchanges=[(rank[k],x) for k,x in moves])
        print({k:v for k,v in info.items() if k not in ("interchanges","topology")},flush=True)
        if complete and (not gain or iteration==0):
            path=root.with_suffix(".tsv")
            data="locus\tshared\ttotal\n"+"".join(f"{i}\t{shared}\t{n}\n" for i,shared,n in parts)
            if path.exists():
                ensure(path.read_text()==data,"partial scores differ")
            else:
                write(path,data)
        staging=root.with_suffix(".tmp")
        staging.write_text(json.dumps(info)+"\n")
        staging.replace(checkpoint)
        if not gain:
            print("stationary",total,all_count,flush=True)
            return
        expected=total+gain
        tree=tree.changed(moves)
    raise ValueError("search limit, extend --limit and resume with the same files")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("start",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("--binary",type=Path)
    p.add_argument("--genes",type=Path,default=GENES)
    p.add_argument("--anchor",type=int,default=20476)
    p.add_argument("--limit",type=int,default=300)
    p.add_argument("--global-every",type=int,default=1)
    a=p.parse_args()
    if a.global_every<=0 or a.limit<0:
        p.error("invalid step controls")
    with TemporaryDirectory() as td:
        binary=a.binary.resolve() if a.binary else Path(td)/"agreement"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(ROOT/"tools/agreement.cpp"),
                            "-o",str(binary)],check=True)
        search(a.start,a.anchor,read_genes(a.genes),binary,a.directory,a.limit,a.global_every)
