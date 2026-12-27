"""Score every fitted angiosperm edge, retaining the original numeric gene labels.

Each of the three stationary search trees is checked in its own neighbourhood.
Only equal descendant sets may be paired. A change of sides requires a new score.
"""
import argparse
from hashlib import sha256
import mmap
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay_inference import ARCHIVE,ROUNDS,STARTS,GENES,endpoint,topology,read_genes
from score_loci import writer,RECORD
from crown_series import control_trees,latest,directions
from partition_search import splits
from topology_search import score,ensure,check_file
from tibo.systematics.loci import summary

FILES=("candidate.tsv.gz","evidence.tsv.gz","quartets.tsv.gz","starts.tsv.gz")
FIELDS=("decisive","ab","gcf","q_ab","min_without_one","pooled_q_ab","strict_mean","strict_after_any_one")


def key(i,series=10):
    return f"i{series}-n{i:05d}"


def flowering(tree,n=20475,series=10):
    _,code=splits(tree)
    full=(1<<n)-1
    crown,=[k for k,v in code.items() if v==full]
    inside=[v for v in tree.pre if code[v]&full==code[v]]
    ensure(inside[0]==crown and len(inside)==2*n-1,"no unique unrooted edge to the full ingroup")
    names={v:key(i,series) for i,v in enumerate(inside,1)}
    table={}
    for v in inside:
        k=names[v]
        table[k]=dict(id=k,parent=names.get(tree.parent[v],""),sample=f"k4-s{v:05d}" if v>0 else "",q1="")
    index={v:i for i,v in enumerate(tree.edges)}
    result={}
    for v in inside:
        if v>0 or v==crown:
            continue
        a,b,c,p=tree.orient(v)
        ensure(p in names and c in names,"sister missing from slice")
        result[code[v]]=(names[v],index[v],(code[a],code[b],code[c]))
    ensure(len(result)==n-2,"wrong number of fitted edges")
    return table,result


def extract(mat,tree,index):
    stride=len(tree.edges)*RECORD.size
    ensure(len(mat)==353*stride,"incomplete all-tip scoring")
    return b"".join(mat[k:k+RECORD.size] for k in range(RECORD.size*index,len(mat),stride))


def side_digest(masks):
    return sha256(b"".join(v.to_bytes(2560,"little") for v in masks)).hexdigest()


def compute(folder,out,genes,binary,tmp,expanded=False):
    home=latest(folder) if expanded else folder/f"joint{ROUNDS}"
    skeleton=topology(home/"solution.nwk")
    table,inside=flowering(skeleton,series=11 if expanded else 10)
    baseline={}
    cells=tmp/"cells"
    score(skeleton,binary,genes,cells=cells)
    with cells.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat, \
             writer(out/FILES[1]) as evidence,writer(out/FILES[2]) as detail:
        detail.writerow(["node","ordered_counts"])
        for i,(mask,(k,edge,arms)) in enumerate(inside.items()):
            data=extract(mat,skeleton,edge)
            parts=list(RECORD.iter_unpack(data))
            report=summary(k,parts)
            table[k]["q1"]=report["q_ab"]
            baseline[mask]=(sha256(data).hexdigest(),{x:report[x] for x in FIELDS})
            if not i:
                evidence.writerow(report.keys())
            evidence.writerow(report.values())
            detail.writerow([k,";".join(",".join(map(str,t)) for t in parts)])
    cells.unlink()
    with writer(out/FILES[0]) as dest:
        dest.writerow(["id","parent","sample","q1"])
        dest.writerows(r.values() for r in table.values())
    print("local census",len(inside),len(table),flush=True)
    with writer(out/FILES[3]) as reports:
        reports.writerow(["start","node","edge","same_arms","arms_sha256","cells_sha256",*FIELDS])
        starts=control_trees(folder) if expanded else ((k,topology(endpoint(folder,k))) for k in STARTS)
        for seed,t in starts:
            _,relative=flowering(t)
            score(t,binary,genes,cells=cells)
            count=identical=0
            with cells.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat:
                for mask,(k,edge,arms) in inside.items():
                    if mask not in relative:
                        reports.writerow([seed,k]+[""]*(4+len(FIELDS)))
                        continue
                    _,j,sides=relative[mask]
                    cells_data=extract(mat,t,j)
                    fingerprint=sha256(cells_data).hexdigest()
                    same=sides==arms
                    if same:
                        previous,result=baseline[mask]
                        ensure(fingerprint==previous,"same arms yielded different quartet counts")
                    else:
                        result=summary(k,list(RECORD.iter_unpack(cells_data)))
                    reports.writerow([seed,k,j,int(same),side_digest(sides),fingerprint,*(result[x] for x in FIELDS)])
                    count+=1
                    identical+=same
            cells.unlink()
            print(seed,"matching",count,"same arms",identical,flush=True)


    if expanded:
        with writer(out/"directions.tsv.gz") as f:
            f.writerow(["node","total","stable","excluded_by"])
            for r in directions(folder):
                f.writerow(r.values())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--binary",type=Path)
    p.add_argument("--output",type=Path,help="create a new folder, otherwise compare with packaged data")
    p.add_argument("--expanded",action="store_true",help="read a completed G11 search")
    args=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        binary=args.binary.resolve() if args.binary else tmp/"agreement"
        if not args.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"agreement.cpp"),
                            "-o",str(binary)],check=True)
        out=args.output or tmp
        if args.output:
            out.mkdir()
        compute(args.archive,out,read_genes(GENES),binary,tmp,args.expanded)
        for name in FILES+(("directions.tsv.gz",) if args.expanded else ()):
            got=check_file(out/name)
            if not args.output:
                ensure(got==check_file(args.archive/"scores"/name),"different result "+name)
            print(name,got)
