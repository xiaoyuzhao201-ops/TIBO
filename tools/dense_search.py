"""Independent searches in a panel guaranteeing pair co-occurrence in both folds."""
import argparse
from contextlib import ExitStack
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from ingroup import build,compile_cpp,search,solve
from topology_search import GENES,read_genes
from restrict_loci import content,restrict,parse_tree,writer
from tibo.systematics import DATA,rows,tsv,dump,ensure,check_file

F=20475
M=17836
Q=10
N=M+Q
PIVOT=M+1
SEEDS=("full","half0","half1")


def prepare(dest):
    counts=[[0,0] for _ in range(F+Q+1)]
    paths=[]
    sizes=[0,0]
    for i,(gene,tree) in enumerate(content(GENES,"locus\ttree")):
        paths.append(gene)
        sizes[i%2]+=1
        for x in parse_tree(tree,F+Q):
            counts[x][i%2]+=1
    selected=[i for i in range(1,F+1) if all(2*u>v for u,v in zip(counts[i],sizes,strict=True))]
    ensure(len(selected)==M and sizes==[177,176],"unexpected observation profile")
    mapping={v:i for i,v in enumerate(selected,1)}
    full={**mapping,**{F+i:M+i for i in range(1,Q+1)}}
    catalog=[dict(tip=k,even=counts[k][0],odd=counts[k][1],label=full.get(k,""),
                  role="external" if k>F else "restricted" if k in mapping else "omitted") for k in range(1,F+Q+1)]
    (dest/"register.tsv").write_text(tsv(catalog))
    manifest=[]
    with ExitStack() as stack:
        tables={}
        for seed in SEEDS:
            for kind in ("internal","external"):
                stream=stack.enter_context(writer(dest/(seed+"-"+kind+".tsv.gz")))
                stream.writerow(["locus","tree"])
                tables[seed,kind]=stream
        for i,(gene,tree) in enumerate(content(GENES,"locus\ttree")):
            present=parse_tree(tree,F+Q)
            n=len(mapping.keys()&present)
            d=len(full.keys()&present)-n
            ensure(paths[i]==gene and n>=4,"incomplete panel")
            for kind,lookup in (("internal",mapping),("external",full)):
                raw=restrict(tree,lookup)
                retained=parse_tree(raw,N)
                ensure(retained=={lookup[x] for x in present if x in lookup},"mismatched restriction")
                for target in ("full","half"+str(i%2)):
                    tables[target,kind].writerow([gene,raw])
            manifest.append(dict(index=i,locus=gene,fold=i%2,internal=n,external=d,
                                 quartets=comb(n+d,4),inside=comb(n,4)))
    (dest/"manifest.tsv").write_text(tsv(manifest))
    print("observability screen",len(selected),"internal",F-len(selected),"remaining",flush=True)
    for k in SEEDS:
        print(k,check_file(dest/(k+"-internal.tsv.gz")),check_file(dest/(k+"-external.tsv.gz")),flush=True)


def start(inp,out,k,tmp,through):
    genes=read_genes(inp/(k+"-internal.tsv.gz"))
    base=out/"search"
    initial=out/"initial.nwk"
    if not initial.exists():
        for method in ("internode","join_internodes"):
            build(tmp/method,method)
        distances=tmp/"distances"
        with distances.open("xb") as f:
            subprocess.run([tmp/"internode",str(M)],input=b"".join(z.split(b"\t")[1]
                for z in genes.splitlines(keepends=True)),stdout=f,check=True)
        report={"source":check_file(inp/(k+"-internal.tsv.gz")),"distances":check_file(distances)}
        with distances.open("rb") as f,(tmp/"nj").open("xb") as g:
            subprocess.run([tmp/"join_internodes",str(M),"nj","1","shuffled"],stdin=f,stdout=g,check=True)
        distances.unlink()
        initial.write_bytes((tmp/"nj").read_bytes())
        report["initial"]=check_file(initial)
        (out/"start.json").write_text(dump(report))
        print(k,report,flush=True)
    else:
        from tibo.validate import read
        meta=read(out/"start.json")
        ensure(check_file(initial)==meta["initial"] and check_file(inp/(k+"-internal.tsv.gz"))==meta["source"],
               "inconsistent restart files")
    if through=="nj":
        return
    build(tmp/"agreement","agreement")
    search(initial,1,genes,tmp/"agreement",base,300,5)
    if through=="nni":
        return
    head=sorted(base.glob("step-*.nwk"))[-1]
    compile_cpp(tmp/"regraft")
    solve(head,genes,tmp/"regraft",tmp/"agreement",out/"spr",pivot=1)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("--seed",choices=SEEDS)
    p.add_argument("--runs",type=Path)
    p.add_argument("--through",choices=("nj","nni","spr"),default="spr")
    a=p.parse_args()
    if not a.seed:
        a.inputs.mkdir(parents=True)
        prepare(a.inputs)
    else:
        ensure(a.runs,"need an output directory")
        out=a.runs/a.seed
        out.mkdir(exist_ok=True,parents=True)
        with TemporaryDirectory() as tmp:
            start(a.inputs,out,a.seed,Path(tmp),a.through)
