"""G53 independent path-disjointness test, with one pass per original numerical tree."""
import argparse
import gzip
import re
import subprocess
import sys
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from tibo.boundary_input import G27
from tibo.early_decisions import source
from tibo.published_panels import numerical
from tibo.systematics import ensure,rows

PANELS=("loci","z24-loci","z24-retained","z24-contracted","z24-raw")
Y=("all","y0","y1","y2")
W=("C","D0","D")
HEAD="panel scope y outer position locus nx ny nz nw A B C U".split()


def masks():
    frame=list(rows(source(G27,"scaffold.tsv.gz")))
    contents=defaultdict(set)
    for r in reversed(frame):
        k=r["node"]
        if r["sample"]: contents[k].add(int(r["left"]))
        ensure(contents[k],"unordered scaffold")
        if r["parent"]: contents[r["parent"]].update(contents[k])
    def leaves(j): return contents["i10-n"+str(j)]
    x=leaves(35761)
    all_tips=set(range(1,20476))
    groups=[x,leaves(33679)-x,leaves(33677)-leaves(33679),leaves(33621)-leaves(33677),
        leaves(35946),leaves(33325),leaves(32809),all_tips-leaves(33324)-leaves(32809)]
    ensure(sum(map(len,groups))==20475 and set.union(*groups)==all_tips and groups[4]=={17413},"bad partition")
    pair=defaultdict(dict)
    for r in rows(source(G27,"matching.tsv.gz")):
        if r["peer"]=="nuclear" and r["policy"] in ("same_unit","literal_runs"):
            pair[r["policy"]][int(r["left"])]=int(r["right"])
    a,b=pair["same_unit"],pair["literal_runs"]
    ensure(len(a)==len(set(a.values()))==8124 and len(b)==7273 and b.items()<=a.items(),"registration")
    ranks={v:i+49 for i,group in enumerate(groups) for v in group}
    masks={}
    for p in PANELS:
        large=p=="loci"
        policy={"unit":a,"runs":b}
        if large: policy={"full":{v:v for v in all_tips},**policy}
        for name,links in policy.items():
            code=bytearray(b"0"*(20485 if large else 9524))
            for u,v in links.items(): code[(u if large else v)-1]=ranks[u]
            masks[p,name]=bytes(code)
    return a,masks


def paired(base,a,p,other):
    usable={int(t) for t in re.findall(rb"[0-9]+",other)}
    code=bytearray(base)
    for u,v in a.items():
        first,second=(u,v) if p=="loci" else (v,u)
        if second not in usable: code[first-1]=48
    return bytes(code)


def compile_worker(exe):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra","-pedantic",str(HERE/"paths.cpp"),"-o",str(exe)],check=True)


def run(trees):
    matches,design=masks()
    streams={p:list(numerical(trees,p)) for p in PANELS}
    ensure(all([g for g,s in data]==[g for g,s in streams["loci"]] for data in streams.values()),"gene order")
    out=defaultdict(list)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"paths"
        compile_worker(exe)
        for k,p in enumerate(PANELS):
            with (Path(tmp)/"input").open("w+b") as f:
                todo=[]
                for j,(gene,tree) in enumerate(streams[p]):
                    scopes={name:body for (panel,name),body in design.items() if p==panel}
                    if k<2:
                        other=streams[PANELS[1-k]][j][1]
                        for name,source_name in (("paired","unit"),("paired_runs","runs")):
                            scopes[name]=paired(scopes[source_name],matches,p,other)
                    f.write(str(len(scopes["unit"])).encode()+b" "+tree+b"\n")
                    for scope,line in scopes.items():
                        f.write(line+b"\n")
                        for y in Y:
                            for w in W:
                                todo.append(((p,scope,y,w),j,gene))
                    f.write(b".\n")
                f.seek(0)
                result=subprocess.run([str(exe)],stdin=f,stdout=subprocess.PIPE,check=True).stdout.splitlines()
                for (key,j,gene),line in zip(todo,result,strict=True):
                    values=tuple(map(int,line.split()))
                    a,b,c,d,*counts=values
                    ensure(len(counts)==4 and min(values)>=0 and a*b*c*d==sum(counts),"incomplete quartet census")
                    out[key].append((*key,str(j),gene,*map(str,values)))
            print(p,len(todo),flush=True)
    table=["\t".join(HEAD)]+["\t".join(row) for part in out.values() for row in part]
    ensure(len(table)==63541,"wrong census size")
    return ("\n".join(table)+"\n").encode()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path,required=True)
    p.add_argument("--output",type=Path)
    opts=p.parse_args()
    data=run(opts.trees)
    print(sha256(data).hexdigest())
    if opts.output:
        with opts.output.open("xb") as f: f.write(gzip.compress(data,mtime=0))
    else:
        ensure(data==gzip.decompress((HERE.parent/"counts/ledger.tsv.gz").read_bytes()),"independent table mismatch")
