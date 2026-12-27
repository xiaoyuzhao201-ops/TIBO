"""Archive and replay an unrooted inference, including unguided starts and NNI trajectories.

No published species topology is used during the search. Read the published
baseline strictly after inference, with the same labels and pooled objective.
"""
import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from topology_search import Topology,adjacency,score,check_file,ensure,write,read_genes,GENES,DATA,ROOT
from partition_search import restore
from tibo.systematics import rows

ARCHIVE=DATA/"inference"
STARTS={"guided":"guided-nj.tre","average":"start-average.tre","nj":"start-nj.tre"}
FINAL={"guided":34,"average":44,"nj":36}
ROUNDS=8
PIVOT=20476


def directory(parent,seed):
    return parent/("search-"+seed)


def endpoint(parent,seed):
    return directory(parent,seed)/f"step-{FINAL[seed]:04d}.nwk"


def input_list(parent,step):
    paths=[directory(parent,s)/"step-0000.nwk" for s in STARTS]
    paths+=[endpoint(parent,s) for s in STARTS]
    prev=[parent/f"joint{k}/solution.nwk" for k in range(1,step)]
    return paths+prev,prev


def topology(path,pivot=PIVOT,n=20485):
    t=Topology(adjacency(path.read_text()),pivot)
    ensure(t.n==n,"wrong terminal universe")
    return t


def score_table(values):
    return "locus\tshared\ttotal\n"+"".join(f"{i}\t{x}\t{n}\n" for i,x,n in values)


def fingerprint(tree):
    return sha256((tree.newick()+"\n").encode()).hexdigest()


def real_counts(file,expected,manifest=None):
    report=list(rows(file))
    total=0
    for r,g in zip(report,rows(DATA/"loci/manifest.tsv") if manifest is None else manifest,strict=True):
        ensure(r["locus"]==g["locus"] and int(r["total"])==comb(int(g["tips"]),4) and
               0<=int(r["shared"])<=int(r["total"]),"invalid score or quartet denominator")
        total+=int(r["shared"])
    ensure(total==expected,"different overall score")


def record(temp,dest):
    """Collect immutable search files from completed runs, not the large temporary matrices."""
    dest.mkdir()
    for seed,original in STARTS.items():
        src=directory(temp,seed)
        out=directory(dest,seed)
        out.mkdir()
        shutil.copyfile(src/"inputs.json",out/"inputs.json")
        shutil.copyfile(temp/original,out/"initial.nwk")
        steps=[json.loads(p.read_text()) for p in sorted(src.glob("step-*.json"))]
        ensure(len(steps)==FINAL[seed]+1 and not steps[-1]["gain"],"incomplete NNI search")
        write(out/"trajectory.json",json.dumps(steps,separators=(",",":"))+"\n")
        for i in (0,FINAL[seed]):
            for suffix in ("nwk","tsv"):
                name=f"step-{i:04d}.{suffix}"
                shutil.copyfile(src/name,out/name)
    for k in range(1,ROUNDS+1):
        name=f"joint{k}"
        (dest/name).mkdir()
        for f in ("solution.nwk","summary.json")+(("values.tsv.gz",) if k==ROUNDS else ()):
            shutil.copyfile(temp/name/f,dest/name/f)
    shutil.copyfile(temp/"permuted.tre",dest/"permuted.nwk")
    shutil.copyfile(temp/"kew.tre",dest/"published.nwk")


def trial(parent,seed,genes,binary,mode,copy_to=None,*,final=None,manifest=None,pivot=PIVOT,n=20485):
    if final is None:
        final=FINAL[seed]
    src=directory(parent,seed)
    signature=json.loads((src/"inputs.json").read_text())
    ensure(signature==dict(initial=check_file(src/"initial.nwk"),anchor=pivot,
           genes=sha256(genes).hexdigest(),algorithm="positive-nni-matching-1",global_every=5),
           "wrong seed or panel")
    steps=json.loads((src/"trajectory.json").read_text())
    ensure(len(steps)==final+1,"bad step count")
    tree=topology(src/"initial.nwk",pivot,n)
    expected=None
    count=0
    if copy_to:
        target=directory(copy_to,seed)
        target.mkdir()
        shutil.copyfile(src/"inputs.json",target/"inputs.json")
    for i,r in enumerate(steps):
        last=i==final
        name=f"step-{i:04d}"
        saved=src/(name+".nwk")
        ensure(fingerprint(tree)==r["topology"] and i==r["iteration"] and
               r["checked"]==(i%5==0 or last) and (not i or r["score"]==expected),
               "incorrect checkpoint "+name)
        ensure((r["gain"]==r["moves"]==r["improvable"]==0 if last else
               r["gain"]>0 and 0<r["moves"]<=r["improvable"]) and r["moves"]==len(r["interchanges"]),
               "incorrect improvement "+name)
        if not i or last:
            ensure(check_file(saved)==r["topology"],"wrong endpoint file")
            real_counts(saved.with_suffix(".tsv"),r["score"],manifest)
        if copy_to:
            write(target/(name+".nwk"),tree.newick()+"\n")
            write(target/(name+".json"),json.dumps(r)+"\n")
            if not i or last:
                shutil.copyfile(saved.with_suffix(".tsv"),target/(name+".tsv"))
        moves=[(tree.edges[j],c) for j,c in r["interchanges"]]
        if mode=="all" or (mode=="endpoints" and (not i or last)):
            total,denom,values,table=score(tree,binary,genes,"both" if r["checked"] else "nni")
            if r["checked"]:
                ensure(total==r["score"],"wrong pooled score")
                if not i or last:
                    ensure(score_table(values)==saved.with_suffix(".tsv").read_text(),"wrong gene scores")
            ensure(tree.select(table)==(moves,r["gain"],r["improvable"]) and
                   r["tied"]==sum(max(y,z)==x for x,y,z,n in table.values()),"different NNI sweep")
        if not last:
            tree=tree.changed(moves)
            expected=r["score"]+r["gain"]
            count+=len(moves)
    print(seed,"sweeps",len(steps)-1,"swaps",count,"score",steps[0]["score"],"->",steps[-1]["score"],flush=True)


def verify(parent,mode,binary,copy_to=None):
    genes=read_genes(GENES)
    if copy_to:
        copy_to.mkdir()
    for seed in STARTS:
        trial(parent,seed,genes,binary,mode,copy_to)
    ensure(fingerprint(topology(parent/"permuted.nwk"))==check_file(directory(parent,"nj")/"step-0000.nwk"),
           "the alternative numeric order changed NJ")
    dp=restore(parent/f"joint{ROUNDS}",GENES,PIVOT)
    for k in range(1,ROUNDS+1):
        paths,expanded=input_list(parent,k)
        info=json.loads((parent/f"joint{k}/summary.json").read_text())
        ensure(info["inputs"]==[dict(digest=check_file(p),score=dp.rescore(topology(p)),expand=p in expanded)
                                for p in paths] and
               dp.rescore(topology(parent/f"joint{k}/solution.nwk"))==info["score"],
               "round input or inherited weight mismatch")
    final=parent/f"joint{ROUNDS}/solution.nwk"
    ensure(check_file(final)==check_file(parent/f"joint{ROUNDS-1}/solution.nwk"),"did not stabilize")
    print("DP",dp.optimum,"of",dp.twice//2,"optimal trees within the specified split set",dp.counts[-1],flush=True)
    if mode!="replay":
        for name,p in (("fitted",final),("published",parent/"published.nwk")):
            t=topology(p)
            overall,denom,values,table=score(t,binary,genes)
            gain=t.select(table)[1]
            if name=="fitted":
                ensure(not gain and overall==dp.optimum and 2*denom==dp.twice,"DP validation failure")
            expected=parent/(name+".tsv")
            if not expected.exists() and mode=="record":
                write(expected,score_table(values))
            ensure(expected.read_text()==score_table(values),"per gene mismatch")
            print(name,overall,denom,"improvable",sum(max(y,z)>x for x,y,z,n in table.values()),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",nargs="?",type=Path,default=ARCHIVE)
    p.add_argument("--mode",choices=("replay","endpoints","all","record"),default="replay")
    p.add_argument("--from-runs",type=Path)
    p.add_argument("--restore-steps",type=Path)
    p.add_argument("--binary",type=Path)
    a=p.parse_args()
    if bool(a.from_runs)!=(a.mode=="record"):
        p.error("use --mode record --from-runs together")
    if a.from_runs:
        record(a.from_runs,a.directory)
    with TemporaryDirectory() as d:
        binary=a.binary.resolve() if a.binary else Path(d)/"agreement"
        if not a.binary and a.mode!="replay":
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"agreement.cpp"),
                            "-o",str(binary)],check=True)
        verify(a.directory,a.mode,binary,a.restore_steps)
