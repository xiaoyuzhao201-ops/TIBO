"""Evaluate terminal prune-and-regraft placements on numbered unrooted trees."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from topology_search import Topology,adjacency,ensure,GENES,read_genes
from replay_inference import ARCHIVE,PIVOT
from tibo.systematics import tsv


def compile_cpp(binary):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",
                    str(HERE/"regraft.cpp"),"-o",str(binary)],check=True)


def run(tree,queries,genes,binary,table=None,block=None,ingroup=0):
    rows=block or min(2*tree.n,32000000//len(queries))
    argv=[str(binary),str(rows)]
    if table:
        argv.append(str(table))
    if ingroup:
        argv.extend(["--ingroup",str(ingroup)])
    data=tree.encode()+(" ".join(map(str,[len(queries),*queries]))+"\n").encode()+genes
    out=subprocess.run(argv,input=data,stdout=subprocess.PIPE,check=True).stdout.decode()
    result=[{k:int(v) if v else None for k,v in r.items()} for r in csv.DictReader(io.StringIO(out),delimiter="\t")]
    ensure([r["tip"] for r in result]==queries,"misaligned terminal results")
    return result


def insertion_edges(tree,tip):
    """Collapse exactly the two duplicates created by suppression of a parent."""
    old=tree.adj[tip][0]
    return [j for j,v in enumerate(tree.pre,1) if tree.parent[v]!=old]


def move(tree,tip,edge):
    """Numbering follows the preorder of the original, before suppression."""
    adj={k:list(v) for k,v in tree.adj.items()}
    v=tree.pre[edge-1]
    u=tree.parent[v]
    old,=adj[tip]
    if v==old or u==old:
        return tree
    a,b=[x for x in adj[old] if x!=tip]
    for child,remove,add in ((a,old,b),(b,old,a),(v,u,old),(u,v,old)):
        adj[child][adj[child].index(remove)]=add
    adj[old]=[tip,u,v]
    return Topology(adj,tree.anchor)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tree",type=Path,default=ARCHIVE/"joint8/solution.nwk")
    p.add_argument("--genes",type=Path,default=GENES)
    p.add_argument("--pivot",type=int,default=PIVOT)
    p.add_argument("--ingroup",type=int,default=0)
    p.add_argument("--binary",type=Path)
    p.add_argument("--block",type=int)
    p.add_argument("--subset",choices=(0,1),type=int)
    p.add_argument("--table",type=Path)
    p.add_argument("queries",type=int,nargs="*")
    a=p.parse_args()
    if a.table:
        ensure(not a.table.exists(),"use a new path for the complete table")
    with TemporaryDirectory() as d:
        binary=a.binary.resolve() if a.binary else Path(d)/"regraft"
        if not a.binary:
            compile_cpp(binary)
        tree=Topology(adjacency(a.tree.read_text()),a.pivot)
        genes=read_genes(a.genes)
        if a.subset is not None:
            genes=b"".join(genes.splitlines(keepends=True)[a.subset::2])
        out=run(tree,a.queries or list(range(1,tree.n+1)),genes,binary,a.table,a.block,a.ingroup)
        print(tsv(out),end="")
