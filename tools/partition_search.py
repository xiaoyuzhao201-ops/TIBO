"""Exact unweighted quartet optimum over a specified set of allowed splits.

Unrooted trees are keyed by the side not containing an arbitrary pivot. No
taxonomy, target topology or source supports are available to this program.
"""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parent))
from topology_search import Topology,adjacency,ensure,check_file,read_genes,GENES,write,ROOT


def splits(tree,expand=False):
    """Enumerate splits, optionally adding both resolutions of each NNI."""
    result=set()
    code={}
    for k in reversed(tree.pre):
        if k>0:
            mask=1<<(k-1)
        else:
            x,y=tree.children[k]
            mask=code[x]|code[y]
            if expand:
                for i,j in ((x,y),(y,x)):
                    if i<0:
                        for v in tree.children[i]:
                            result.add(code[v]|code[j])
        code[k]=mask
        result.add(mask)
    return result,code


def masks(paths,expanded,pivot):
    all_masks=set()
    n=None
    for p in paths:
        tree=Topology(adjacency(p.read_text()),pivot)
        ensure(n is None or n==tree.n,"different sample sets")
        n=tree.n
        all_masks.update(splits(tree,p in expanded)[0])
    return n,all_masks


class PartitionSpace:
    def __init__(self,n,allowed):
        self.n=n
        self.mask=sorted(allowed,key=lambda x:(x.bit_count(),x))
        self.lookup={m:i for i,m in enumerate(self.mask)}
        self.children=[]
        by_first=defaultdict(list)
        self.count=0
        for i,m in enumerate(self.mask):
            marker=(m&-m).bit_length()
            options=[]
            if m.bit_count()>1:
                # Exactly one child of each disjoint bipartition contains
                # the first member. For a subset, XOR gives its complement.
                for a in by_first[marker]:
                    x=self.mask[a]
                    if x&m==x and (b:=self.lookup.get(m^x)) is not None:
                        options.append((a,b))
                ensure(options,"cluster has no possible partition")
            self.count+=len(options)
            self.children.append(options)
            by_first[marker].append(i)
        ensure(self.mask[-1].bit_count()==n-1,"invalid full split")

    def score(self,binary,genes,cache=None,individual=None):
        with TemporaryDirectory() as td:
            inp=Path(td)/"query"
            used=0
            with inp.open("wb") as f:
                f.write(f"{self.n} {len(self.mask)}\n".encode())
                remap=[cache.lookup.get(m) for m in self.mask] if cache else None
                for i,(m,options) in enumerate(zip(self.mask,self.children,strict=True)):
                    tip=0 if options else m.bit_length()
                    f.write(f"{tip} {len(options)}\n".encode())
                    for a,b in options:
                        field=""
                        if cache:
                            old=remap[i]
                            val=cache.values[old].get((remap[a],remap[b])) if old is not None else None
                            used+=val is not None
                            field=" *" if val is None else " "+str(val)
                        f.write(f"{a} {b}{field}\n".encode())
                f.write(genes)
            with inp.open("rb") as f:
                if cache:
                    print("cached",used,"new",self.count-used,flush=True)
                args=[str(binary)]+(["reuse"] if cache else [])
                if individual:
                    ensure(not cache and not individual.exists(),"per-gene counts require an uncached run and a new file")
                    args.extend(["per-gene",str(individual)])
                output=subprocess.run(args,stdin=f,stdout=subprocess.PIPE,check=True).stdout
        self.read(output)
        if individual:
            ensure(individual.stat().st_size==8*self.count*self.genes,"incomplete per-gene count matrix")
        return output

    def read(self,values):
        fields=values.splitlines()
        ensure(len(fields)==self.count+1,"incomplete tripartition counts")
        self.genes,self.twice=map(int,fields[0].split())
        ensure(self.genes and self.twice>=0 and self.twice%2==0,"bad quartet total")
        tab=iter(map(int,fields[1:]))
        self.values=[]
        for options in self.children:
            self.values.append({split:next(tab) for split in options})

    def rescore(self,tree):
        total=0
        _,code=splits(tree)
        for k in tree.pre:
            if k<0:
                x,y=(code[i] for i in tree.children[k])
                if (x&-x)>(y&-y):
                    x,y=y,x
                total+=self.values[self.lookup[code[k]]][self.lookup[x],self.lookup[y]]
        ensure(0<=total<=self.twice and total%2==0,"inconsistent source score")
        return total//2

    def solve(self,pivot):
        best=[]
        opt=[]
        counts=[]
        for vals in self.values:
            if not vals:
                best.append(0)
                opt.append([])
                counts.append(1)
                continue
            choices=[(best[a]+best[b]+v,(a,b)) for (a,b),v in vals.items()]
            top=max(s for s,_ in choices)
            winners=[ab for delta,ab in choices if delta==top]
            counts.append(sum(counts[a]*counts[b] for a,b in winners))
            best.append(top)
            opt.append(winners)
        ensure(0<=best[-1]<=self.twice and best[-1]%2==0,"invalid best doubled score")
        self.winners=opt
        self.counts=counts
        self.best=best
        self.optimum=best[-1]//2
        # Count global maximizing topologies using each split. A reachable
        # cluster can occur at most once in any complete solution.
        above=[0]*len(best)
        above[-1]=1
        for i in reversed(range(len(best))):
            for a,b in opt[i]:
                above[a]+=above[i]*counts[b]
                above[b]+=above[i]*counts[a]
        self.uses=[x*y for x,y in zip(above,counts,strict=True)]
        ensure(sum(self.uses)==counts[-1]*(2*self.n-3),"incomplete optimum accounting")
        # Only spell out the representative. A printable subtree for
        # every possible orientation has quadratic storage even on a
        # balanced topology. The integer DAG already carries every tie.
        text=["("]
        pending=[len(opt)-1]
        while pending:
            k=pending.pop()
            if type(k)==str:
                text.append(k)
            elif opt[k]:
                a,b=opt[k][0]
                pending.extend([")",b,",",a,"("])
            else:
                text.append("x"+str(self.mask[k].bit_length()))
        text.append(f",x{pivot});")
        tree=Topology(adjacency("".join(text)),pivot)
        ensure(self.rescore(tree)==self.optimum,"incorrect traceback")
        return tree

    def export(self):
        yield "id\ttip\ta\tb\tvalue\toptimal_subtree\tuses\n"
        for i,v in enumerate(self.values):
            if not v:
                yield f"{i}\t{self.mask[i].bit_length()}\t\t\t0\t1\t{self.uses[i]}\n"
            else:
                for (a,b),value in v.items():
                    selected=int((a,b) in self.winners[i])
                    yield f"{i}\t\t{a}\t{b}\t{value}\t{selected}\t{self.uses[i]}\n"


def restore(folder,genes,pivot,space_factory=PartitionSpace):
    """Check a local cache by reconstructing all allowed partitions and the maximizing tree."""
    info=json.loads((folder/"summary.json").read_text())
    ensure(info["genes_sha256"]==check_file(genes) and info["pivot"]==pivot and
           info["method"]=="complete-split-union-1","incompatible cache")
    masks=[]
    counts=[]
    with gzip.open(folder/"values.tsv.gz","rt") as f:
        ensure(next(f).strip()=="id\ttip\ta\tb\tvalue\toptimal_subtree\tuses","bad partition score header")
        for line in f:
            i,tip,a,b,weight,chosen,uses=line.rstrip().split("\t")
            k=int(i)
            if tip:
                ensure(k==len(masks) and not a and not b and 1<=int(tip)<=info["tips"],"bad terminal record")
                masks.append(1<<(int(tip)-1))
            else:
                ensure(0<=int(a)<k and 0<=int(b)<k and k in (len(masks),len(masks)-1),"bad child")
                x,y=masks[int(a)],masks[int(b)]
                if k==len(masks):
                    masks.append(x|y)
                ensure(x&y==0 and masks[k]==x|y,"bad subpartition")
                counts.append((k,int(a),int(b),int(weight)))
    space=space_factory(info["tips"],set(masks))
    ensure(masks==space.mask and len(masks)==info["clusters"] and len(counts)==space.count==info["tripartitions"],
           "incomplete space")
    space.twice=info["total"]*2
    space.genes=info["genes"]
    space.values=[]
    iterator=iter(counts)
    for k,children in enumerate(space.children):
        row={}
        for a,b in children:
            i,x,y,value=next(iterator)
            ensure((i,x,y)==(k,a,b) and 0<=value<=space.twice,"partition order or value error")
            row[a,b]=value
        space.values.append(row)
    result=space.solve(pivot)
    ensure(result.newick()==(folder/"solution.nwk").read_text().strip() and info["score"]==space.optimum and
           info["ties"]==str(space.counts[-1]) and info["forced"]==space.uses.count(space.counts[-1])-space.n,
           "cache optimum mismatch")
    with gzip.open(folder/"values.tsv.gz","rt") as f:
        ensure(all(actual==expected for actual,expected in zip(f,space.export(),strict=True)),"traceback mismatch")
    return space


def run(inputs,expanded,pivot,binary,genes,dest,cache_folder=None,individual=None):
    ensure(inputs and len(set(inputs))==len(inputs) and set(expanded)<=set(inputs),"input selection")
    n,allowed=masks(inputs,expanded,pivot)
    print("samples",n,"clusters",len(allowed),"tip occurrences",sum(m.bit_count() for m in allowed),flush=True)
    space=PartitionSpace(n,allowed)
    print("tripartitions",space.count,flush=True)
    cache=restore(cache_folder,genes,pivot) if cache_folder else None
    space.score(binary,read_genes(genes),cache,individual)
    tree=space.solve(pivot)
    summary=dict(method="complete-split-union-1",pivot=pivot,tips=n,genes=space.genes,
                 genes_sha256=check_file(genes),clusters=len(allowed),tripartitions=space.count,
                 allowed_internal=len(allowed)-n,score=space.optimum,total=space.twice//2,
                 ties=str(space.counts[-1]),forced=space.uses.count(space.counts[-1])-n,
                 inputs=[])
    for path in inputs:
        source=Topology(adjacency(path.read_text()),pivot)
        value=space.rescore(source)
        ensure(value<=space.optimum,"missed input")
        summary["inputs"].append(dict(digest=check_file(path),score=value,expand=path in expanded))
    print(summary,flush=True)
    dest.mkdir()
    write(dest/"solution.nwk",tree.newick()+"\n")
    with (dest/"values.tsv.gz").open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",filename="",mtime=0) as stream:
        for line in space.export():
            stream.write(line.encode())
    write(dest/"summary.json",json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("input",nargs="+",type=Path)
    p.add_argument("--expand",type=Path,action="append",default=[])
    p.add_argument("--binary",type=Path)
    p.add_argument("--individual",type=Path,help="temporary little-endian uint64 table, loci by partitions")
    p.add_argument("--reuse",type=Path,help="read a locally generated score cache. Omit for fresh verification")
    p.add_argument("--genes",type=Path,default=GENES)
    p.add_argument("--pivot",type=int,default=20476)
    args=p.parse_args()
    with TemporaryDirectory() as d:
        binary=args.binary.resolve() if args.binary else Path(d)/"value"
        if not args.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(ROOT/"tools/partition_values.cpp"),
                            "-o",str(binary)],check=True)
        run(args.input,set(args.expand),args.pivot,binary,args.genes,args.directory,args.reuse,args.individual)
