"""Rebuild all four-way quartet cells for the published and sensitivity panels."""
import argparse
import gzip
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"tools")]
from score_loci import writer
from tibo.systematics import DATA, rows, ensure, check_file
from tibo.systematics.tree import Index
from tibo.systematics.panels import PANELS,PAIR,summary,path,contraction
from tibo.locus_science import content

RECORD=struct.Struct("<4H4Q")
PRODUCTS=("evidence.tsv.gz","quartets.tsv.gz")


def prepare(panel,query,staging=None):
    folder,ref,n,ext,nloci=staging or (path(panel),*PANELS[panel][1:])
    tree=Index(rows(DATA/("genetic/"+ref+".tsv.gz")))
    ids={k:i+1 for i,k in enumerate(tree.pre)}
    edges=[]
    manifest=list(rows(folder/"manifest.tsv"))
    ensure(len(manifest)==len({r["locus"] for r in manifest})==nloci and len(tree.tips)==n,
           "unexpected panel dimensions or duplicate gene")
    with query.open("w",encoding="ascii") as stream:
        print(n+ext,len(tree.pre),file=stream)
        for k in tree.pre:
            t=tree.records[k]["sample"]
            print(ids.get(tree.parent[k],0),tree.position[t]+1 if t else 0,file=stream)
            if k!=tree.root and not t:
                edges.append(k)
        with gzip.open(folder/"topologies.tsv.gz","rt",encoding="ascii") as f:
            ensure(next(f)=="locus\ttree\n","wrong gene tree header")
            for i,(line,r) in enumerate(zip(f,manifest,strict=True),1):
                locus,newick=line.rstrip().split("\t")
                ensure(locus==r["locus"] and (ref=="nuclear" or locus==str(i)) and newick.count(",")+1==int(r["tips"]),
                       "wrong gene tree size or order")
                stream.write(line)
    ensure(len(edges)==n-2,"reference is not binary")
    return edges,nloci


def run(panel,binary,tmp,dest,staging=None):
    query=tmp/"query"
    result=tmp/"counts"
    edges,n=prepare(panel,query,staging)
    with query.open("rb") as f,result.open("wb") as out:
        subprocess.run([str(binary)],stdin=f,stdout=out,check=True)
    stride=len(edges)*RECORD.size
    data=result.read_bytes()
    ensure(len(data)==stride*n,"incomplete results")
    with writer(dest/PRODUCTS[0]) as evidence,writer(dest/PRODUCTS[1]) as detail:
        detail.writerow(["node","ordered_counts"])
        for i,node in enumerate(edges):
            records=[RECORD.unpack_from(data,j) for j in range(i*RECORD.size,len(data),stride)]
            report=summary(node,records)
            if i==0:
                evidence.writerow(report.keys())
            evidence.writerow(report.values())
            detail.writerow([node,";".join(",".join(map(str,t)) for t in records)])
    print(panel,len(edges),"x",n,flush=True)


def compare(first,second):
    def cells(d):
        return content(d/PRODUCTS[1],"node\tordered_counts")
    obs=changed=lost=resolved=0
    for (k,x),(j,y) in zip(cells(first),cells(second),strict=True):
        ensure(j==k,"wrong aligned edge")
        for a,b in zip(x.split(";"),y.split(";"),strict=True):
            raw,reduced=(tuple(map(int,s.split(","))) for s in (a,b))
            contraction(raw,reduced)
            obs+=1
            changed+=a!=b
            lost+=reduced[7]-raw[7]
            resolved+=sum(raw[4:7])
    print("matched",obs,"changed",changed,"resolved before",resolved,"lost",lost,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,help="create a new directory. Without this option verify frozen tables")
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        binary=a.binary.resolve() if a.binary else tmp/"polytomy"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(ROOT/"tools/polytomy.cpp"),
                            "-o",str(binary)],check=True)
        dest=a.output or tmp
        if a.output:
            dest.mkdir()
        for panel in PANELS:
            out=dest/path(panel).name
            out.mkdir()
            run(panel,binary,tmp,out)
            for name in PRODUCTS:
                got=check_file(out/name)
                if not a.output:
                    ensure(got==check_file(path(panel)/name),"changed matrix "+panel+"/"+name)
                print(name,got,flush=True)
        for reduced,full in PAIR.items():
            print(full,reduced,flush=True)
            compare(dest/path(full).name,dest/path(reduced).name)
