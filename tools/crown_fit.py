"""Conditional fit on an explicit angiosperm sample universe.

Allow every root placement, every exterior topology, all observed ingroup
splits of the specified training runs, and alternative resolutions around
each winning split. Do not feed full-panel alternatives into a half fit.
"""
import argparse
import gzip
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from boundary_space import BoundarySpace,compile_rotations,recover,project
from expanded_search import (REGRAFT,GENES,PIVOT,topology,neighbourhood,copy_tree,alternatives,
                              runs,check_file,read_genes,splits,restore,ensure,read,verify)
from replay_regraft import seed
from partition_search import Topology,adjacency
from tibo.systematics import DATA,rows
from replay_inference import score_table,score

M=20475
N=M+10


def genes(k,tmp):
    if k=="full":
        return GENES
    name=tmp/"half.gz"
    with name.open("xb") as dest:
        with gzip.GzipFile(fileobj=dest,filename="",mode="wb",mtime=0) as f:
            f.write(b"locus\ttree\n")
            f.writelines(read_genes(GENES).splitlines(keepends=True)[int(k[-1])::2])
    return name


def tree_sets(files,expanded):
    allowed=set()
    for p in files:
        t=topology(p)
        allowed.update(project(splits(t,p in expanded)[0],M))
    return allowed


def initial(archive,kind,tmp):
    # Standalone fits. Every topology used in a half search depends
    # only on that half of the original input roster.
    ensure(kind in ("half0","half1"),"unknown training split")
    verify(archive,kind,restore=tmp)
    start=seed(archive,kind)
    earliest=start.parent/"step-0000.nwk"
    end=archive/kind/"solution.nwk"
    paths=[earliest,start,*sorted((tmp/kind).glob("round-*.nwk")),end]
    return tree_sets(paths,{start,end})


def add_free(archive,stage):
    folder=archive/f"fit{stage}"
    source=restore(folder,GENES,PIVOT)
    return project(source.mask,M)


def add_blind(archive):
    t=Topology(adjacency((archive/"internal/solution.nwk").read_text()),1)
    ensure(t.n==M,"missing ingroup terminals")
    return splits(t,True)[0]


def gap(fit):
    return project(neighbourhood(fit),M)-fit.lookup.keys()


def select_roots(fit):
    records=[]
    for left,right,count in fit.roots():
        x=min((left,right),key=lambda v:(v.bit_count(),v))
        records.append(dict(tips=x.bit_count(),cluster=fit.lookup[x],solutions=str(count)))
    ensure(sum(int(r["solutions"]) for r in records)==fit.counts[-1],"missing roots")
    return records


def trial(archive,kind,folder,number,src,include,extra,raw,tmp,binary=None,prior=None):
    before=0
    if prior is not None:
        allowed=project(prior.mask,M)
        before=len(allowed)
        allowed.update(project(neighbourhood(prior),M))
    elif kind=="full":
        allowed=set()
    else:
        allowed=initial(archive,kind,tmp)
    if kind!="full":
        ensure(not src and not include,"full fits cannot guide the cross-fit")
    if src:
        allowed.update(add_free(archive,src))
    if include:
        allowed.update(add_blind(archive))
    if extra:
        for label in extra:
            ensure(label.startswith("bound-"+kind+"-"),"mixing training subsets")
            verify(archive,label,restore=tmp)
            last=archive/label/"solution.nwk"
            allowed.update(tree_sets([*sorted((tmp/label).glob("round-*.nwk")),last],{last}))
    ensure(len(allowed)>=2*M-3,"missing initial candidates")
    dest=folder/f"step{number}"
    print(kind,number,"unrooted",len(allowed),"including leaf edges, added",len(allowed)-before,flush=True)
    if binary:
        fit=BoundarySpace(N,allowed,M,PIVOT)
        print("partitions",fit.count,flush=True)
        fit.score(binary,read_genes(raw),prior)
        tree=fit.solve(PIVOT)
    else:
        fit=recover(dest,raw)
        ensure(allowed==project(fit.mask,M),"changed internal split universe")
        if prior:
            remap=[fit.lookup[m] for m in prior.mask]
            for i,row in enumerate(prior.values):
                for (a,b),value in row.items():
                    ensure(value==fit.values[remap[i]][remap[a],remap[b]],"reused weight changed")
    if prior:
        ensure(fit.optimum>=prior.optimum and fit.twice==prior.twice,"different panel or lost score")
    info=dict(method="complete-split-union-1",pivot=PIVOT,tips=N,genes=fit.genes,
          genes_sha256=check_file(raw),clusters=len(fit.mask),tripartitions=fit.count,
          allowed_internal=len(fit.mask)-N,score=fit.optimum,total=fit.twice//2,
          ties=str(fit.counts[-1]),forced=fit.uses.count(fit.counts[-1])-N,
          boundary=M,unrooted_internal=len(allowed)-M,studies=kind,
          round=number,free_step=src,include_blind=include,scans=extra,
          roots=select_roots(fit),missing_neighbours=len(gap(fit)))
    if binary:
        copy_tree(fit,dest,tree,info)
    else:
        ensure(read(dest/"summary.json")==info,"conditional fit metadata")
    alternatives(fit,dest,bool(binary))
    print(info,flush=True)
    return fit


def baseline(folder,fit,tmp,raw,make):
    t=topology(folder/"solution.nwk")
    compiler=tmp/"agree"
    subprocess.run(["c++","-O3","-std=c++17",str(HERE/"agreement.cpp"),"-o",compiler],check=True)
    value,den,per_gene,table=score(t,compiler,read_genes(raw))
    ensure(value==fit.optimum and den*2==fit.twice,"score does not match complete quartet census")
    from optimize_spr import visible
    ensure(not t.select(visible(t,table,M))[0],"conditional NNI improvement on fitted tree")
    scores=folder/"scores.tsv"
    if make:
        with scores.open("x") as f:
            f.write(score_table(per_gene))
    ensure(score_table(per_gene)==scores.read_text(),"inconsistent gene contributions")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("kind",choices=("full","half0","half1"))
    cli.add_argument("--archive",type=Path,default=REGRAFT)
    cli.add_argument("--append",type=int)
    cli.add_argument("--free-step",type=int)
    cli.add_argument("--include-blind",action="store_true")
    cli.add_argument("--scan",action="append",default=[])
    cli.add_argument("--matrix",type=Path,help="recount every weight without a cache")
    cli.add_argument("--finish",action="store_true",help="after the last step, archive per-gene scores")
    a=cli.parse_args()
    root=a.archive/"crown"/a.kind
    with TemporaryDirectory() as d:
        tmp=Path(d)
        raw=genes(a.kind,tmp)
        exe=tmp/"rotations"
        if a.append:
            ensure(a.append>=1 and not a.matrix and not a.finish,"incompatible commands")
            root.mkdir(parents=True,exist_ok=True)
            prior=recover(root/f"step{a.append-1}",raw) if a.append>1 else None
            compile_rotations(exe)
            trial(a.archive,a.kind,root,a.append,a.free_step,a.include_blind,a.scan,raw,tmp,exe,prior)
            return
        ensure(not a.free_step and not a.include_blind and not a.scan,"additional inputs require --append")
        j=0
        fit=None
        while (root/f"step{j+1}").exists():
            j+=1
            folder=root/f"step{j}"
            meta=read(folder/"summary.json")
            fit=trial(a.archive,a.kind,root,j,meta["free_step"],meta["include_blind"],meta["scans"],
                      raw,tmp,prior=fit)
        ensure(fit and not gap(fit),"not all adjacent rotations considered")
        if a.matrix:
            compile_rotations(exe)
            before=fit.values
            fit.score(exe,read_genes(raw),individual=a.matrix)
            ensure(fit.values==before,"different rotated weights")
        baseline(folder,fit,tmp,raw,a.finish)


if __name__=="__main__":
    main()
