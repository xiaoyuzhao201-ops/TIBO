"""Re-estimate an unrooted tree without external labels, summaries or guide trees."""
import argparse
import json
import shutil
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from math import comb

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from restrict_loci import restrict,writer,content,parse_tree,ensure,rows,tsv,check_file
from topology_search import GENES,read_genes,search
from optimize_spr import solve,compile_cpp

FLOWERS=20475
PIVOT=1  # arbitrary traversal vertex, no assumption about rooting


def prepare(out):
    manifest=list(rows(GENES.parent/"manifest.tsv"))
    mapping={i:i for i in range(1,FLOWERS+1)}
    present=set()
    profile=[]
    target=out/"ingroup.tsv.gz"
    with writer(target) as dest:
        dest.writerow(["locus","tree"])
        for (gene,tree),r in zip(content(GENES,"locus\ttree"),manifest,strict=True):
            original=parse_tree(tree,FLOWERS+10)
            subset=restrict(tree,mapping)
            ids=parse_tree(subset,FLOWERS)
            ensure(original&mapping.keys()==ids and len(ids)==int(r["flowering"]) and r["locus"]==gene,
                   "induced terminal set mismatch")
            dest.writerow([gene,subset])
            present|=ids
            profile.append(dict(locus=gene,tips=len(ids),quartets=comb(len(ids),4)))
    ensure(len(profile)==353 and present==mapping.keys(),"incomplete terminal union")
    (out/"manifest.tsv").write_text(tsv(profile))
    print("induced",check_file(target),"quartets",sum(r["quartets"] for r in profile),flush=True)


def build(exe,name):
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/(name+".cpp")),"-o",exe],check=True)


def blind(out,tmp,mode):
    out.mkdir(exist_ok=True)
    prepare(out)
    if mode=="prepare":
        return
    genes=read_genes(out/"ingroup.tsv.gz")
    distances=tmp/"distances"
    for k in ("internode","join_internodes","agreement"):
        build(tmp/k,k)
    with distances.open("xb") as f:
        subprocess.run([tmp/"internode",str(FLOWERS)],input=b"".join(x.split(b"\t")[1]
            for x in genes.splitlines(keepends=True)),stdout=f,check=True)
    print("distances",check_file(distances),flush=True)
    initial=out/"initial.nwk"
    with distances.open("rb") as f,initial.open("xb") as g:
        subprocess.run([tmp/"join_internodes",str(FLOWERS),"nj","1","shuffled"],stdin=f,stdout=g,check=True)
    distances.unlink()
    if mode=="nj":
        return
    base=out/"search"
    search(initial,PIVOT,genes,tmp/"agreement",base,300,5)
    if mode=="nni":
        return
    head=sorted(base.glob("step-*.nwk"))[-1]
    compile_cpp(tmp/"regraft")
    solve(head,genes,tmp/"regraft",tmp/"agreement",out/"spr",pivot=PIVOT)


def archive(runs,base):
    dest=base/"search-internal"
    dest.mkdir(parents=True)
    for f in ("manifest.tsv","initial.nwk"):
        shutil.copyfile(runs/f,dest/f)
    src=runs/"search"
    shutil.copyfile(src/"inputs.json",dest/"inputs.json")
    steps=[json.loads(p.read_text()) for p in sorted(src.glob("step-*.json"))]
    ensure(len(steps)==37 and not steps[-1]["gain"],"wrong final stage")
    (dest/"trajectory.json").write_text(json.dumps(steps,separators=(",",":"))+"\n")
    for i in (0,len(steps)-1):
        for ext in ("tsv","nwk"):
            f=f"step-{i:04d}."+ext
            shutil.copyfile(src/f,dest/f)


def verify_seed(base,tmp,mode,initial):
    from replay_inference import trial
    saved=base/"search-internal"
    if initial:
        blind(tmp,tmp,"nj")
        ensure((saved/"initial.nwk").read_bytes()==(tmp/"initial.nwk").read_bytes(),"different blind NJ tree")
    else:
        prepare(tmp)
    ensure(check_file(tmp/"manifest.tsv")==check_file(saved/"manifest.tsv"),"changed list of induced trees")
    if mode!="replay":
        build(tmp/"agreement","agreement")
    trial(base,"internal",read_genes(tmp/"ingroup.tsv.gz"),tmp/"agreement",mode,final=36,pivot=PIVOT,
          n=FLOWERS,manifest=list(rows(saved/"manifest.tsv")))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path,nargs="?")
    p.add_argument("--archive",type=Path,help="run the reproducibility audit of the ingroup starting tree")
    p.add_argument("--from-runs",type=Path)
    p.add_argument("--mode",choices=("replay","endpoints","all"),default="replay")
    p.add_argument("--nj",action="store_true",help="rebuild the distance matrix and NJ before the audit")
    p.add_argument("--through",choices=("prepare","nj","nni","spr"),default="spr")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        if a.archive:
            ensure(not a.out,"choose either archive or new search")
            if a.from_runs:
                archive(a.from_runs,a.archive)
            verify_seed(a.archive,Path(d),a.mode,a.nj)
        else:
            ensure(a.out and not a.from_runs and not a.nj,"missing output")
            blind(a.out,Path(d),a.through)
