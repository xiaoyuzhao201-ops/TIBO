"""G14. Replay each internal trajectory, close the exterior rotations and save constrained optima.

The only fit dependency shared across seeds is the observation-based roster.
All distances, topologies, moves, and candidate splits come from the seed's
own genes. Replaying an archive never launches extra optimization rounds.
"""
import argparse,json,sys,shutil
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from dense_search import (prepare,start,M,N,PIVOT,SEEDS,read_genes,tsv,dump,ensure,check_file,rows,solve)
from replay_inference import trial,topology,score,score_table
from replay_regraft import ledger,replay,compilers
from crown_fit import select_roots
from expanded_search import copy_tree,alternatives,neighbourhood
from boundary_space import BoundarySpace,recover,project,compile_rotations
from partition_search import splits
from optimize_spr import visible
from tibo.validate import read
from tibo.systematics import DATA


def store_inputs(inp,dest,make):
    for name in ("register.tsv","manifest.tsv","full-external.tsv.gz"):
        target=dest/name
        if make and not target.exists():
            shutil.copyfile(inp/name,target)
        ensure(check_file(target)==check_file(inp/name),"input identity mismatch")
    return read_checks(inp)


def read_checks(inp):
    return {key:check_file(inp/key) for key in sorted(f.name for f in inp.iterdir() if not f.name.startswith("."))}


def compact_search(folder,run):
    files=sorted((run/"search").glob("step-*.json"))
    steps=[read(f) for f in files]
    ensure(len(steps)>1 and not steps[-1]["gain"] and all(x["gain"]>0 for x in steps[:-1]),
           "incomplete initial search")
    with TemporaryDirectory(dir=folder.parent) as d:
        dest=Path(d)/"search"
        dest.mkdir()
        for key in ("start.json","initial.nwk"):
            shutil.copyfile(run/key,dest/key)
        shutil.copyfile(run/"search/inputs.json",dest/"inputs.json")
        (dest/"trajectory.json").write_text(json.dumps(steps,separators=(",",":"))+"\n")
        for i in (0,len(steps)-1):
            for ext in ("tsv","nwk"):
                name=f"step-{i:04d}."+ext
                shutil.copyfile(run/"search"/name,dest/name)
        dest.rename(folder)


def compact_spr(folder,run):
    if not folder.is_dir():
        with TemporaryDirectory(dir=folder.parent) as d:
            target=Path(d)/"copy"
            ledger(run,target)
            target.rename(folder)


def denominators(inp,seed,external):
    return [dict(locus=r["locus"],tips=int(r["internal"])+(int(r["external"]) if external else 0))
            for r in rows(inp/"manifest.tsv") if seed=="full" or seed[-1]==r["fold"]]


def internal(home,inp,seed,run,mode,scan,agreement,tmp,nj,through):
    folder=home/"search-internal"
    genes=read_genes(inp/(seed+"-internal.tsv.gz"))
    inputs=denominators(inp,seed,False)
    if run and not folder.exists():
        compact_search(folder,run)
    if nj:
        temp=tmp/"fresh"
        temp.mkdir()
        start(inp,temp,seed,tmp,"nj")
        ensure(read(temp/"start.json")==read(folder/"start.json") and
               check_file(temp/"initial.nwk")==check_file(folder/"initial.nwk"),"different NJ seed")
    info=read(folder/"start.json")
    ensure(info["source"]==check_file(inp/(seed+"-internal.tsv.gz")) and
           info["initial"]==check_file(folder/"initial.nwk"),"incorrect NJ source")
    count=len(read(folder/"trajectory.json"))-1
    trial(home,"internal",genes,agreement,mode,tmp,final=count,manifest=inputs,pivot=1,n=M)
    if through=="nni":
        return
    source=folder/f"step-{count:04d}.nwk"
    spr=home/"internal"
    if run:
        compact_spr(spr,run/"spr")
    replay(spr,"internal",source,1,topology(source,1,M),0,genes,inputs,mode,scan,agreement,tmp)
    final=spr/"solution.nwk"
    allowed=set()
    for path in [*sorted((tmp/"search-internal").glob("step-*.nwk")),
                 *sorted((tmp/"internal").glob("round-*.nwk")),final]:
        tree=topology(path,1,M)
        expand=path.name==source.name or path==final
        allowed.update(splits(tree,expand)[0])
    ensure(len(allowed)>=2*M-3 and all(not x&1 for x in allowed),"wrong internal candidates")
    print(seed,"all trajectory splits and local alternatives",len(allowed),flush=True)
    return allowed


def measure(step,seed,raw,allowed,prior,number,history,rotation,make):
    print(seed,"stage",number,"unrooted splits",len(allowed),flush=True)
    write=make and not step.exists()
    if write:
        fit=BoundarySpace(N,allowed,M,PIVOT)
        fit.score(rotation,read_genes(raw),cache=prior)
        tree=fit.solve(PIVOT)
    else:
        fit=recover(step,raw,PIVOT,M)
        ensure(allowed==project(fit.mask,M),"incorrect observed bipartition set")
    if prior:
        ensure(fit.optimum>=prior.optimum and fit.twice==prior.twice,"changed quartet population")
        mapping=[fit.lookup[k] for k in prior.mask]
        for i,row in enumerate(prior.values):
            for (a,b),v in row.items():
                ensure(fit.values[mapping[i]][mapping[a],mapping[b]]==v,"cached tripartition changed")
    missing=project(neighbourhood(fit),M)-allowed
    info=dict(method="complete-split-union-1",pivot=PIVOT,tips=N,genes=fit.genes,
        genes_sha256=check_file(raw),clusters=len(fit.mask),tripartitions=fit.count,
        allowed_internal=len(fit.mask)-N,score=fit.optimum,total=fit.twice//2,
        ties=str(fit.counts[-1]),forced=fit.uses.count(fit.counts[-1])-N,
        boundary=M,unrooted_internal=len(allowed)-M,studies=seed,round=number,
        scans=history,roots=select_roots(fit),missing_neighbours=len(missing))
    ensure(fit.counts[-1]<=32,"expand the tie export before continuing")
    print(info,flush=True)
    if write:
        copy_tree(fit,step,tree,info)
    else:
        ensure(read(step/"summary.json")==info,"wrong search certificate")
    alternatives(fit,step,write,PIVOT)
    return fit,missing


def confirm(home,step,number,fit,raw,manifest,run,mode,scan,agreement,tmp):
    """A positive move at any represented tie enlarges the next finite search."""
    additions=set()
    labels=[]
    for i in range(fit.counts[-1]):
        name=f"probe-{number}-{i}"
        folder=home/name
        source=step/(f"alternative-{i}.nwk" if i else "solution.nwk")
        text=read_genes(raw)
        if not folder.exists() and run:
            out=run/name
            if not (out/"summary.json").exists():
                solve(source,text,scan,agreement,out,pivot=PIVOT,ingroup=M)
            compact_spr(folder,out)
        replay(folder,name,source,PIVOT,topology(source,PIVOT,N),M,text,manifest,mode,scan,agreement,tmp)
        info=read(folder/"summary.json")
        ensure(info["score"]-info["improvement"]==fit.optimum,"incorrect constrained starting score")
        if info["improvement"]:
            labels.append(name)
            end=folder/"solution.nwk"
            for path in [*sorted((tmp/name).glob("round-*.nwk")),end]:
                additions.update(project(splits(topology(path,PIVOT,N),path==end)[0],M))
        else:
            ensure(info["sweeps"]==1,"unrecorded trajectory")
    return labels,additions


def run(seed,archive,inp,runs,tmp,mode,nj,through,matrix):
    make=runs is not None
    home=archive/seed
    if make:
        home.mkdir(exist_ok=True,parents=True)
    w=runs/seed if make else None
    scan,agreement=compilers(tmp)
    allowed=internal(home,inp,seed,w,mode,scan,agreement,tmp,nj,through)
    if through in ("nni","internal"):
        return
    rotation=tmp/"rotations"
    compile_rotations(rotation)
    raw=inp/(seed+"-external.tsv.gz")
    manifest=denominators(inp,seed,True)
    number,prior,scans=1,None,[]
    while True:
        step=home/f"step{number}"
        fit,missing=measure(step,seed,raw,allowed,prior,number,scans,rotation,make)
        if not missing:
            if through=="neighbours":
                return
            scans,missing=confirm(home,step,number,fit,raw,manifest,w,mode,scan,agreement,tmp)
            if not scans:
                break
            ensure(missing-allowed,"positive movement without a new split")
        else:
            scans=[]
        prior=fit
        allowed.update(missing)
        number+=1
        ensure(number<100,"inspect conditional search progress")
    del prior
    ensure(not (home/f"step{number+1}").exists(),"additional fit after a stationary result")
    if matrix:
        before=fit.values
        fit.score(rotation,read_genes(raw),individual=matrix)
        ensure(fit.values==before,"uncached tripartition census changed")
        del before
    tree=topology(step/"solution.nwk",PIVOT,N)
    score_sum,total,records,table=score(tree,agreement,read_genes(raw))
    ensure(score_sum==fit.optimum and total*2==fit.twice and not tree.select(visible(tree,table,M))[0],
           "wrong optimum or nonstationary final NNI")
    final=home/"scores.tsv"
    if make and not final.exists():
        final.write_text(score_table(records))
    ensure(final.read_text()==score_table(records),"different individual locus contributions")
    print("complete",seed,step,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("seed",choices=SEEDS)
    ap.add_argument("--archive",type=Path,default=DATA/"dense")
    ap.add_argument("--input",type=Path,help="generated by dense_search.py, default regenerates from the original panel")
    ap.add_argument("--from-runs",type=Path,help="construct archive from completed ingroup runs, otherwise replay only")
    ap.add_argument("--mode",choices=("replay","endpoints","all"),default="replay")
    ap.add_argument("--through",choices=("nni","internal","neighbours","final"),default="final")
    ap.add_argument("--nj",action="store_true",help="recalculate internode distances and reconstruct NJ")
    ap.add_argument("--matrix",type=Path,help="save a fresh complete tripartition-by-locus table")
    a=ap.parse_args()
    with TemporaryDirectory() as temp:
        tmp=Path(temp)
        inp=a.input or tmp/"input"
        if not a.input:
            inp.mkdir()
            prepare(inp)
        if a.from_runs:
            a.archive.mkdir(exist_ok=True,parents=True)
        store_inputs(inp,a.archive,bool(a.from_runs))
        run(a.seed,a.archive,inp,a.from_runs,tmp,a.mode,a.nj,a.through,a.matrix)
