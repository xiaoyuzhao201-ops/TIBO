"""Observation-rich panel. Local support, root placements, rotations and omissions.

Each analysis has its own destination. Without --make the chosen result is
independently recomputed in a temporary directory and compared byte for byte.
"""
import argparse
from hashlib import sha256
import mmap
from pathlib import Path
import subprocess,sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from dense_fit import (M,N,PIVOT,DATA,check_file,read,rows,ensure,topology,score,
                       compile_rotations,read_genes,recover)
from half_checks import evaluate,variants,METRICS,edge_grade,pooled_grade
from score_inferred import extract,side_digest,summary,RECORD,flowering,writer
from omit_inference import scan,GENES
from root_votes import publish,project,masks,split,reduced
from crown_series import within


def latest(archive,seed):
    base=archive/seed
    items=sorted(base.glob("step[0-9]*"),key=lambda p:int(p.name[4:]))
    ensure(items and [p.name for p in items]==["step"+str(i+1) for i in range(len(items))],"missing search step")
    data=read(items[-1]/"summary.json")
    ensure(data["studies"]==seed and data["boundary"]==M and data["round"]==len(items)
           and not data["missing_neighbours"] and (base/"scores.tsv").is_file(),"unfinished conditional fit")
    for i in range(int(data["ties"])):
        final=read(base/f"probe-{len(items)}-{i}/summary.json")
        ensure(final["score"]==data["score"] and final["sweeps"]==1 and final["improvement"]==0,
               "missing terminal stationarity test")
    return items[-1]


def topology_of(file):
    return topology(file,PIVOT,N)


def internal(tree):
    return flowering(tree,n=M,series=14)


def fit_omissions(archive,dest,tmp,matrix):
    base=latest(archive,"full")
    raw=archive/"full-external.tsv.gz"
    fit=recover(base,raw,PIVOT,M)
    if matrix is None:
        matrix=tmp/"matrix"
        exe=tmp/"rotations"
        compile_rotations(exe)
        old=fit.values
        fit.score(exe,read_genes(raw),individual=matrix)
        ensure(fit.values==old,"fresh weights differ")
        del old
    _,indices=internal(topology_of(base/"solution.nwk"))
    node={fit.lookup[m]:i for m,(i,_,_) in indices.items()}
    expected=list(rows(archive/"full/scores.tsv"))
    loci=[r["locus"] for r in expected]
    ensure(loci==(GENES.parent/"genes.txt").read_text().splitlines(),"incorrect source loci")
    with matrix.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
        scan(fit,m,dest,node,loci,expected)


def roots(archive,dest,tmp,binary):
    base=latest(archive,"full")
    source=archive/"full-external.tsv.gz"
    manifest=[dict(locus=r["locus"],flowering=r["internal"],external=r["external"])
              for r in rows(archive/"manifest.tsv")]
    _,focal=internal(topology_of(base/"solution.nwk"))
    full=(1<<M)-1
    hits={k:[] for k in focal}
    total=0
    for label,path in variants(base):
        root=dest/label
        with TemporaryDirectory(dir=tmp) as d:
            publish(path,root,Path(d),binary,n=M,genes=source,manifest=manifest)
        info=read(root/"summary.json")
        ensure(1 in info["root"],"root of constrained tree is not an optimum on its induced split set")
        ref=project(path,M)
        positions=masks(ref)
        options={int(r["root"]):sum(1<<(int(v)-1) for v in r["terminals"].split(","))
                 for r in rows(root/"positions.tsv")}
        ensure(set(info["root"])<=options.keys()<=set(reduced(ref)) and
               all(split(ref,j,positions)==m for j,m in options.items()),"root projection error")
        total+=len(options)
        known=set(positions.values())
        for m,failures in hits.items():
            if m not in known:
                failures.append(label+"@absent")
            else:
                failures.extend(f"{label}@{k}" for k,v in options.items() if within(m,v,full))
    with writer(dest/"directions.tsv.gz") as f:
        f.writerow(["node","total","stable","excluded_by"])
        for m,(k,_,_) in focal.items():
            f.writerow([k,total,int(not hits[m]),",".join(hits[m])])


def full_scores(archive,dest,tmp,exe):
    base=latest(archive,"full")
    raw=read_genes(archive/"full-external.tsv.gz")
    original={int(r["label"]):int(r["tip"]) for r in rows(archive/"register.tsv") if r["role"]=="restricted"}
    ensure(set(original)==set(range(1,M+1)),"missing translation to original roster")
    sample={f"k4-s{v:05d}":f"k4-s{u:05d}" for v,u in original.items()}
    all_cells={}
    patterns={}
    names={}
    seen={}
    tmpcells=tmp/"cells"
    with writer(dest/"branches.tsv.gz") as check,writer(dest/"quartets.tsv.gz") as details, \
             writer(dest/"evidence.tsv.gz") as evidence,writer(dest/"alternatives.tsv.gz") as differences, \
             writer(dest/"alternative-cells.tsv.gz") as extra:
        details.writerow(["node","ordered_counts"])
        extra.writerow(["neighbourhood","ordered_counts"])
        differences.writerow(["representative","node","neighbourhood"])
        for rank,(label,path) in enumerate(variants(base)):
            tree=topology_of(path)
            table,edges=internal(tree)
            todo=[]
            present=set()
            for m,(k,i,arms) in edges.items():
                tag=side_digest(arms)
                node=names.setdefault(m,k if not rank else "r"+str(rank)+"-"+k)
                if not rank:
                    patterns[node]=tag
                present.add(node)
                seen[node]=seen.get(node,0)+1
                if tag not in all_cells:
                    all_cells[tag]=len(all_cells)+1
                    todo.append((tag,node,m,i,k))
                if rank and patterns.get(node)!=tag:
                    differences.writerow([rank,node,all_cells[tag]])
            if rank:
                for node in patterns:
                    if node not in present:
                        differences.writerow([rank,node,""])
            if not todo:
                continue
            value,total,_,comparisons=score(tree,exe,raw)
            score(tree,exe,raw,cells=tmpcells)
            expected=read(base/"summary.json")
            ensure((value,total)==(expected["score"],expected["total"]),"full score drift")
            with tmpcells.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat:
                for tag,node,m,i,k in todo:
                    blob=extract(mat,tree,i)
                    data=list(RECORD.iter_unpack(blob))
                    report=summary(node,data)
                    ensure(pooled_grade(report)!="worse" and tuple(report["quartets_"+x] for x in ("ab","ac","bc"))
                            ==comparisons[tree.edges[i]][:3],"bad local counts")
                    if not rank:
                        table[k]["q1"]=report["q_ab"]
                        if all_cells[tag]==1:
                            evidence.writerow(report.keys())
                        evidence.writerow(report.values())
                    (details if not rank else extra).writerow([node if not rank else all_cells[tag],
                        ";".join(",".join(map(str,v)) for v in data)])
                    item=dict(node=node,neighbourhood=all_cells[tag],tips=m.bit_count(),
                        split_sha256=sha256(m.to_bytes(2560,"little")).hexdigest(),arms_sha256=tag,
                        cells_sha256=sha256(blob).hexdigest(),representative=int(not rank),first_tree=label)
                    for fold in (0,1):
                        sub=summary(node,data[fold::2])
                        key="half"+str(fold)
                        item[key]=edge_grade(sub)
                        item[key+"_pooled"]=pooled_grade(sub)
                        for field in METRICS:
                            item[key+"_"+field]=sub[field]
                    if all_cells[tag]==1:
                        check.writerow(item.keys())
                    check.writerow(item.values())
            tmpcells.unlink()
            if not rank:
                with writer(dest/"candidate.tsv.gz") as f:
                    f.writerow(["id","parent","sample","q1"])
                    for r in table.values():
                        if r["sample"]:
                            r["sample"]=sample[r["sample"]]
                        f.writerow(r.values())
            print("fitted tree",rank,"neighbourhoods",len(todo),"total",len(all_cells),flush=True)
    ensure(len(patterns)==M-2 and sum(seen.values())==(rank+1)*(M-2),"missing local test")


def fit(archive,which,dest,tmp,matrix):
    if which=="omissions":
        fit_omissions(archive,dest,tmp,matrix)
        return
    binary=tmp/"compiled"
    src=HERE/("root_votes.cpp" if which=="roots" else "agreement.cpp")
    subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",src,"-o",binary],check=True)
    if which=="roots":
        roots(archive,dest,tmp,binary)
    elif which=="full":
        full_scores(archive,dest,tmp,binary)
    else:
        evaluate(latest(archive,which),int(which[-1]),binary,tmp,dest,n=M,
                 source=archive/"full-external.tsv.gz",ledger=archive/which/"scores.tsv",series=14)


def fingerprints(d):
    return {p.relative_to(d):check_file(p) for p in d.rglob("*") if p.is_file() and not p.name.startswith(".")}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("analysis",choices=("half0","half1","full","omissions","roots"))
    p.add_argument("--archive",type=Path,default=DATA/"dense")
    p.add_argument("--matrix",type=Path,help="full split-by-locus matrix from dense_fit.py")
    p.add_argument("--make",action="store_true")
    a=p.parse_args()
    home=a.archive/"analysis"
    saved=home/a.analysis
    if a.make:
        home.mkdir(exist_ok=True)
        ensure(not saved.exists(),"existing destination")
    with TemporaryDirectory(dir=home if a.make else None) as td:
        tmp=Path(td)
        dest=tmp/"result"
        dest.mkdir()
        fit(a.archive,a.analysis,dest,tmp,a.matrix)
        if a.make:
            dest.rename(saved)
        else:
            ensure(fingerprints(saved)==fingerprints(dest),"analysis changed")
            print("verified",a.analysis)
