"""Enlarge the permitted splits using full-panel trajectories and *all* maximizing trees.

The fixed point is local to this deterministic closure operation. No APG
names, species topology, support metadata or held-out runs enter the fit.
"""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay_regraft import (REGRAFT,ARCHIVE,ROUNDS,GENES,PIVOT,PRIMARY,verify,read,
                            topology,read_genes,ensure,check_file,dump)
from replay_inference import input_list
from partition_search import PartitionSpace,Topology,adjacency,restore,splits,masks


def neighbourhood(space):
    """Local alternatives around every reachable optimal edge, without a product expansion."""
    seen=set()
    for i,options in enumerate(space.winners):
        if not space.uses[i]:
            continue
        for a,b in options:
            for v,w in ((a,b),(b,a)):
                for left,right in space.winners[v]:
                    for k in (left,right):
                        seen.add(space.mask[k]|space.mask[w])
    return seen


def trace(space,pivot,rank):
    """Unique mixed-radix traceback with the canonical representative at rank zero."""
    ensure(0<=rank<space.counts[-1],"traceback outside the solution set")
    def group(i,x):
        if not space.winners[i]:
            ensure(x==0,"terminal with multiple histories")
            return "x"+str(space.mask[i].bit_length())
        for a,b in space.winners[i]:
            ways=space.counts[a]*space.counts[b]
            if x<ways:
                u,v=divmod(x,space.counts[b])
                return "("+group(a,u)+","+group(b,v)+")"
            x-=ways
        raise ValueError("missing traceback")
    result=Topology(adjacency("("+group(-1,rank)+",x"+str(pivot)+");"),pivot)
    ensure(space.rescore(result)==space.optimum,"alternative optimum does not match")
    return result


def alternatives(space,folder,make,pivot=PIVOT):
    # Files are for scanning individual tied optima. All counts and all
    # neighbours were obtained directly on the DAG, regardless of this limit.
    if space.counts[-1]>32:
        return
    for i in range(space.counts[-1]):
        p=folder/(f"alternative-{i}.nwk" if i else "solution.nwk")
        text=trace(space,pivot,i).newick()+"\n"
        if make and i:
            p.write_text(text)
        else:
            ensure(text==p.read_text(),"wrong tied solution")


def copy_tree(space,folder,tree,info):
    ensure(not folder.exists(),"new output folder required")
    with TemporaryDirectory(dir=folder.parent) as d:
        stage=Path(d)/"stage"
        stage.mkdir()
        (stage/"summary.json").write_text(dump(info))
        (stage/"solution.nwk").write_text(tree.newick()+"\n")
        with (stage/"values.tsv.gz").open("xb") as f,gzip.GzipFile(fileobj=f,mode="wb",filename="",mtime=0) as g:
            for row in space.export():
                g.write(row.encode())
        stage.rename(folder)


def runs(archive,names,restored):
    for name in names:
        ensure(name in PRIMARY or name.startswith("confirm"),"independent half entered the full fit")
        if not (restored/name).exists():
            verify(archive,name,restore=restored)
        yield name,sorted((restored/name).glob("round-*.nwk"))+[archive/name/"solution.nwk"]


def initial(archive,restored):
    """Reconstruct the first two DP rounds exactly as originally run."""
    inputs,expand=input_list(ARCHIVE,ROUNDS+1)
    _,run=next(runs(archive,["search"],restored))
    inputs.extend(p for p in run if ".nni" not in p.name)
    expand.append(run[-1])
    for j in (1,2):
        root=archive/"refit"/f"joint{j}"
        info=read(root/"summary.json")
        space=restore(root,GENES,PIVOT)
        n,allowed=masks(inputs,set(expand),PIVOT)
        ensure(n==space.n and allowed==space.lookup.keys(),"initial candidate splits differ")
        ensure(info["inputs"]==[dict(digest=check_file(p),score=space.rescore(topology(p)),expand=p in expand)
                                  for p in inputs],"initial path scores differ")
        result=root/"solution.nwk"
        inputs.append(result)
        expand.append(result)
        print("refit",j,info["score"],"solutions",info["ties"],flush=True)
    ensure(check_file(inputs[-1])==check_file(inputs[-2]),"initial iteration changed")
    return space


def extend(archive,number,labels,restored,base,binary=None):
    """One deterministic expansion followed by exact optimization inside that set."""
    root=archive/f"fit{number}"
    initial=set(base.mask)
    allowed=initial|neighbourhood(base)
    inherited=len(allowed)-len(initial)
    added=[]
    expected=[]
    for label,paths in runs(archive,labels,restored):
        before=len(allowed)
        digests=[]
        for p in paths:
            t=topology(p)
            allowed.update(splits(t,p==paths[-1])[0])
            digests.append(check_file(p))
        expected.append(paths[-1])
        added.append(dict(run=label,trees=len(paths),added=len(allowed)-before,
                          digests=sha256("".join(digests).encode("ascii")).hexdigest()))
    make=binary is not None
    if make:
        fit=PartitionSpace(base.n,allowed)
        fit.score(binary,read_genes(GENES),base)
        tree=fit.solve(PIVOT)
    else:
        fit=restore(root,GENES,PIVOT)
        ensure(set(fit.mask)==allowed,"wrong candidate set")
        # A cached weight always refers to the same three disjoint sets.
        remap=[fit.lookup[m] for m in base.mask]
        for i,row in enumerate(base.values):
            for (a,b),value in row.items():
                ensure(value==fit.values[remap[i]][remap[a],remap[b]],"reused weight changed")
    for p in expected:
        ensure(fit.rescore(topology(p))==read(p.parent/"summary.json")["score"],"endpoint score mismatch")
    ensure(fit.optimum>=base.optimum and fit.twice==base.twice and fit.genes==base.genes,"loss during expansion")
    gaps=len(neighbourhood(fit)-allowed)
    info=dict(method="complete-split-union-1",pivot=PIVOT,tips=fit.n,genes=fit.genes,
              genes_sha256=check_file(GENES),clusters=len(allowed),tripartitions=fit.count,
              allowed_internal=len(allowed)-fit.n,score=fit.optimum,total=fit.twice//2,
              ties=str(fit.counts[-1]),forced=fit.uses.count(fit.counts[-1])-fit.n,
              round=number,previous=base.optimum,added_by_neighbours=inherited,
              missing_neighbours=gaps,inputs=added)
    if make:
        copy_tree(fit,root,tree,info)
    else:
        ensure(info==read(root/"summary.json"),"inconsistent fit summary")
    alternatives(fit,root,make)
    print("fit",number,fit.optimum,"of",fit.twice//2,"trees",fit.counts[-1],
          "allowed",len(allowed)-fit.n,"tripartitions",fit.count,"missing",gaps,flush=True)
    return fit


def compiler(tmp):
    binary=tmp/"score"
    subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",
                    str(HERE/"partition_values.cpp"),"-o",binary],check=True)
    return binary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=REGRAFT)
    p.add_argument("--append",type=int,help="generate the next numbered closure step")
    p.add_argument("--start",action="append",default=[],help="include every checkpoint from one new run")
    p.add_argument("--matrix",type=Path,help="independently recompute final weights and export per-locus matrix")
    a=p.parse_args()
    base=a.archive
    with TemporaryDirectory() as d:
        tmp=Path(d)
        if a.append:
            k=a.append
            ensure(k>=1 and not a.matrix and len(a.start)==len(set(a.start)),"invalid generation request")
            prior=base/(f"fit{k-1}" if k>1 else "refit/joint2")
            extend(base,k,a.start,tmp,restore(prior,GENES,PIVOT),compiler(tmp))
            return
        ensure(not a.start,"starts require --append")
        space=initial(base,tmp)
        latest=0
        included=[]
        while (base/f"fit{latest+1}").is_dir():
            latest+=1
            info=read(base/f"fit{latest}/summary.json")
            names=[item["run"] for item in info["inputs"]]
            included+=names
            space=extend(base,latest,names,tmp,space)
        ensure(latest and set(PRIMARY)<=set(included) and len(included)==len(set(included)) and
               not info["missing_neighbours"],"incomplete expanded search")
        if a.matrix:
            before=space.values
            space.score(compiler(tmp),read_genes(GENES),individual=a.matrix)
            ensure(space.values==before,"independent weighted recount mismatch")
            print("all weights rechecked without cache",flush=True)


if __name__=="__main__":
    main()
