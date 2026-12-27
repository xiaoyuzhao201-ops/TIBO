"""Two-way validation of de novo topologies on disjoint sets of published gene trees.

Hold out even/odd entries of the source roster before computing the starting
distances. Learn a topology on one side, freeze it, and assess its exact score,
neighbourhoods and local alternatives on the other side. No species tree is
required for the two fits. Comparison to the full fit is descriptive only.
"""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
import mmap
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay_inference import ARCHIVE,GENES,topology,read_genes,trial,score,score_table,directory,write
from score_inferred import extract,flowering,side_digest,RECORD
from score_loci import writer
from tibo.systematics import DATA,rows,ensure,check_file,tsv,dump
from tibo.systematics.loci import summary
from prepare_inference import generate

DEFAULT=DATA/"crossfit"
LAST=(41,54)
METRICS=("decisive","ab","ac","bc","other","gcf","q_ab","q_ac","q_bc","pooled_q_ab",
         "strict_mean","strict_after_any_one","min_without_one","quartets_ab","quartets_ac","quartets_bc")


def prepare(folder):
    """Regenerate the two numeric input families from data/loci alone."""
    folder.mkdir(exist_ok=True)
    contents=read_genes(GENES).splitlines(keepends=True)
    ensure(len(contents)==353,"wrong gene roster")
    for j in range(2):
        name=f"group{j}"
        generate(GENES,folder/(name+".tre"),split=str(j))
        with (folder/(name+".tsv.gz")).open("xb") as dest:
            with gzip.GzipFile(fileobj=dest,filename="",mode="wb",mtime=0) as out:
                out.write(b"locus\ttree\n")
                out.writelines(contents[j::2])


def record(runs,archive):
    archive.mkdir()
    for j,last in enumerate(LAST):
        name=f"group{j}"
        folder=directory(archive,name)
        source=runs/(name+"-search")
        folder.mkdir()
        shutil.copyfile(runs/(name+"-nj.tre"),folder/"initial.nwk")
        shutil.copyfile(source/"inputs.json",folder/"inputs.json")
        steps=[json.loads(p.read_text()) for p in sorted(source.glob("step-*.json"))]
        ensure(len(steps)==last+1 and steps[-1]["gain"]==0,"missing terminal steps")
        write(folder/"trajectory.json",json.dumps(steps,separators=(",",":"))+"\n")
        for i in (0,last):
            for ext in ("tsv","nwk"):
                k=f"step-{i:04d}."+ext
                shutil.copyfile(source/k,folder/k)


def edge_grade(r):
    if not r["decisive"]:
        return "missing"
    if r["strict_after_any_one"]==1:
        return "robust"
    if r["strict_mean"]==1:
        return "majority"
    return "minority_or_equal"


def pooled_grade(r):
    ab,ac,bc=(r["quartets_"+k] for k in ("ab","ac","bc"))
    if not ab+ac+bc:
        return "missing"
    return "better" if ab>max(ac,bc) else "tie" if ab==max(ac,bc) else "worse"


def summarize(tests):
    return dict(total=len(tests),train_robust=sum(r["train"]=="robust" for r in tests),
        train_robust_test_majority=sum(r["train"]=="robust" and r["test_strict_mean"]==1 for r in tests),
        train_robust_test_missing=sum(r["train"]=="robust" and r["test"]=="missing" for r in tests),
        both_robust=sum(r["train"]==r["test"]=="robust" for r in tests),
        test_best_pooled=dict(sorted(Counter(r["test_pooled"] for r in tests).items())),
        heldout=dict(sorted(Counter(r["test"] for r in tests).items())))


def validate(archive,out,binary,tmp,mode):
    full=read_genes(GENES)
    parts=full.splitlines(keepends=True)
    manifest=list(rows(DATA/"loci/manifest.tsv"))
    ensure(len(parts)==len(manifest)==353,"panel size mismatch")
    targets=flowering(topology(ARCHIVE/"joint8/solution.nwk"))[1]
    keep={r["source"] for r in rows(ARCHIVE/"hierarchy.tsv.gz")}
    trees=[topology(directory(archive,f"group{j}")/f"step-{last:04d}.nwk") for j,last in enumerate(LAST)]
    indices=[flowering(t)[1] for t in trees]
    names=[{s:f"h{j}-"+v[0][4:] for s,v in edges.items()} for j,edges in enumerate(indices)]
    # Group IDs are local to a training tree. Match folds by the exact same sample mask only.
    report={}
    good=[]
    for j,(tree,last) in enumerate(zip(trees,LAST,strict=True)):
        name=f"group{j}"
        fitted=b"".join(parts[j::2])
        held=b"".join(parts[1-j::2])
        trial(archive,name,fitted,binary,mode,final=last,manifest=manifest[j::2])
        train=list(rows(directory(archive,name)/f"step-{last:04d}.tsv"))
        test_score,test_total,test_gene,test_table=score(tree,binary,held)
        write(out/(name+"-heldout.tsv"),score_table(test_gene))
        for (gene,shared,n),r in zip(test_gene,manifest[1-j::2],strict=True):
            ensure(str(gene)==r["locus"],"test genes outside holdout")
        cells=tmp/"cells"
        score(tree,binary,full,cells=cells)
        records=[]
        with cells.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mat:
            for mask,(k,i,arms) in indices[j].items():
                key=names[j][mask]
                data=extract(mat,tree,i)
                rows_here=list(RECORD.iter_unpack(data))
                a=summary(key,rows_here[j::2])
                b=summary(key,rows_here[1-j::2])
                truth=test_table[tree.edges[i]]
                ensure(tuple(b["quartets_"+x] for x in ("ab","ac","bc"))==truth[:3],"inconsistent NNI scoring")
                ensure(pooled_grade(a)!="worse","training edge still improvable")
                ref=targets[mask][0] if mask in targets else ""
                other=names[1-j].get(mask,"")
                r=dict(edge=key,tips=mask.bit_count(),mask_sha256=sha256(mask.to_bytes(2560,"little")).hexdigest(),
                    incident_sha256=side_digest(arms),cells_sha256=sha256(data).hexdigest(),
                    other=other,identical_arms=int(arms==indices[1-j][mask][2]) if other else "",
                    candidate=ref,g10=int(ref in keep),train=edge_grade(a),test=edge_grade(b),
                    train_pooled=pooled_grade(a),test_pooled=pooled_grade(b))
                for label,values in (("train",a),("test",b)):
                    r.update({label+"_"+m:values[m] for m in METRICS})
                records.append(r)
        cells.unlink()
        with writer(out/(name+"-edges.tsv.gz")) as f:
            f.writerow(records[0].keys())
            f.writerows(r.values() for r in records)
        good.append({r["candidate"] for r in records if r["g10"] and r["train"]==r["test"]=="robust"
                     and r["train_pooled"]=="better" and r["test_pooled"]=="better"})
        report[name]=dict(train=len(train),test=len(test_gene),
            in_sample=sum(int(r["shared"]) for r in train),in_denominator=sum(int(r["total"]) for r in train),
            held_out=test_score,held_denominator=test_total,
            data=check_file(out/(name+"-edges.tsv.gz")),independent_fit=summarize(records),
            both_fits=summarize([r for r in records if r["other"]]),
            both_same_arms=summarize([r for r in records if r["identical_arms"]]),
            g10_descriptive=summarize([r for r in records if r["g10"]]),
            strong_g10_descriptive=len(good[j]),training_ties=sum(r["train_pooled"]=="tie" for r in records))
        print(name,report[name],flush=True)
    joint=indices[0].keys()&indices[1].keys()
    shared=targets.keys()&joint
    report.update(shared=len(joint),both_in_candidate=len(shared),
        all_same_sides=sum(targets[s][2]==indices[0][s][2]==indices[1][s][2] for s in shared),
        both_in_g10=sum(targets[s][0] in keep for s in shared),
        strong_in_g10=len(good[0]&good[1]),
        held_out_score=sum(r["held_out"] for r in report.values()),
        denominator=sum(r["held_denominator"] for r in report.values()))
    write(out/"summary.json",dump(report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare",type=Path)
    p.add_argument("--archive",type=Path,default=DEFAULT)
    p.add_argument("--from-runs",type=Path)
    p.add_argument("--binary",type=Path)
    p.add_argument("--mode",choices=("replay","endpoints","all"),default="endpoints")
    a=p.parse_args()
    if a.prepare:
        prepare(a.prepare)
        sys.exit(0)
    if a.from_runs:
        record(a.from_runs,a.archive)
    with TemporaryDirectory() as d:
        tmp=Path(d)
        out=tmp/"result"
        out.mkdir()
        binary=a.binary.resolve() if a.binary else tmp/"agreement"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"agreement.cpp"),
                           "-o",str(binary)],check=True)
        validate(a.archive,out,binary,tmp,a.mode)
        for f in sorted(out.iterdir()):
            stored=a.archive/f.name
            if a.from_runs:
                shutil.copyfile(f,stored)
            else:
                ensure(check_file(stored)==check_file(f),"cross-validation drift "+f.name)
            print(f.name,check_file(f))
