"""Recompute the full branch-by-locus matrix from published topologies offline."""
import argparse
from contextlib import contextmanager
import csv
import gzip
import io
import mmap
from pathlib import Path
import shlex
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA, rows, ensure, check_file
from tibo.systematics.tree import Index
from tibo.systematics.loci import LOCI, FOCAL, DETAIL, summary

RECORD=struct.Struct("<4H3Q")
PRODUCTS=("evidence.tsv.gz","focus.tsv.gz","quartets.tsv.gz")


def compile_binary(path,compiler="c++"):
    subprocess.run([*shlex.split(compiler),"-std=c++17","-O3","-Wall","-Wextra",
                    str(ROOT/"tools/quartets.cpp"),"-o",str(path)],check=True)


def prepare(folder,path,partial):
    tree=Index(rows(DATA/"kew4/kew4.tsv.gz"))
    ids={k:i+1 for i,k in enumerate(tree.pre)}
    edges=[]
    observed=[]
    manifest=list(rows(folder/"manifest.tsv"))
    loci=(LOCI/"genes.txt").read_text().splitlines()
    ensure(len(manifest)==353 or partial,"expecting all 353 trees")
    ensure([r["locus"] for r in manifest]==loci[:len(manifest)],"unexpected gene order")
    with path.open("w",encoding="ascii") as stream:
        print(20485,len(tree.pre),file=stream)
        for k in tree.pre:
            t=tree.records[k]["sample"]
            print(ids.get(tree.parent[k],0),int(t[4:]) if t else 0,file=stream)
            if k!=tree.root and not t:
                edges.append(k)
        with gzip.open(folder/"topologies.tsv.gz","rt",encoding="ascii") as f:
            ensure(next(f)=="locus\ttree\n","unexpected topology header")
            for line,item in zip(f,manifest,strict=True):
                locus,newick=line.rstrip().split("\t")
                ensure(locus==item["locus"] and newick.count(",")+1==int(item["tips"]),
                       "unexpected gene or size")
                observed.append(locus)
                stream.write(line)
    ensure(len(edges)==20473 and set(FOCAL)<=set(edges),"reference drift")
    return edges,observed


@contextmanager
def writer(path):
    with path.open("xb") as f, gzip.GzipFile(fileobj=f,filename="",mode="wb",compresslevel=5,mtime=0) as z:
        with io.TextIOWrapper(z,encoding="ascii",newline="") as out:
            yield csv.writer(out,delimiter="\t",lineterminator="\n")


def write_results(dest,edges,loci,result):
    stride=len(edges)*RECORD.size
    ensure(result.stat().st_size==stride*len(loci),"incomplete quartet output")
    with result.open("rb") as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat, \
            writer(dest/PRODUCTS[0]) as evidence, writer(dest/PRODUCTS[1]) as focus, \
            writer(dest/PRODUCTS[2]) as detail:
        focus.writerow(["locus","node",*DETAIL])
        detail.writerow(["node","ordered_counts"])
        for i,node in enumerate(edges):
            records=[RECORD.unpack_from(mat,k) for k in range(i*RECORD.size,len(mat),stride)]
            report=summary(node,records)
            if i==0:
                evidence.writerow(report.keys())
            evidence.writerow(report.values())
            if node in FOCAL:
                for locus,t in zip(loci,records,strict=True):
                    focus.writerow([locus,node,*t])
            detail.writerow([node,";".join(",".join(map(str,t)) for t in records)])
            if (i+1)%2000==0:
                print("scored",i+1,flush=True)


def run(folder,tmp,dest,binary,partial=False):
    ref=tmp/"reference"
    result=tmp/"scored"
    edges,loci=prepare(folder,ref,partial)
    print("scoring",len(edges),"x",len(loci),flush=True)
    with ref.open("rb") as f,result.open("wb") as out:
        subprocess.run([str(binary.resolve())],stdin=f,stdout=out,check=True)
    print("full integer counts",result.stat().st_size,flush=True)
    write_results(dest,edges,loci,result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=LOCI)
    p.add_argument("--output",type=Path,help="write new products instead of verifying packaged ones")
    p.add_argument("--binary",type=Path)
    p.add_argument("--compiler",default="c++")
    p.add_argument("--partial",action="store_true",help="small diagnostic run only")
    a=p.parse_args()
    if a.partial and not a.output:
        p.error("partial requires --output")
    with TemporaryDirectory() as tmpstr:
        tmp=Path(tmpstr)
        binary=a.binary
        if not binary:
            binary=tmp/"quartets"
            compile_binary(binary,a.compiler)
        dest=a.output or tmp
        if a.output:
            dest.mkdir(exist_ok=True)
        run(a.source,tmp,dest,binary,a.partial)
        for name in PRODUCTS:
            got=check_file(dest/name)
            if not a.output:
                ensure(got==check_file(LOCI/name),"changed matrix "+name)
            print(name,got)
