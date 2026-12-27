"""Across-release replication for identically registered specimen sets and locus IDs.

Compare *the same observed terminals at each locus* after suppressing all
degree-two vertices. Do not align by scientific names or fill missing tips.
"""
import argparse
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE)]
from restrict_loci import restrict,trees,parse_tree
from tibo.systematics import ensure,dump,tsv,check_file
from tibo.systematics.registry import registered_inputs
from tibo.systematics.genetic import match

from tibo.systematics.paired import DIR,PRIMARY,GROUPS,PANELS,summaries,path

def pairs():
    registry,keys,_,raw,_=registered_inputs()
    original=match(raw["kew4"],raw["nuclear"],complete=True)
    allpairs=match(keys["kew4"],keys["nuclear"],complete=True)
    ensure(len(allpairs)==7401 and len(set(allpairs.values()))==len(allpairs),"unexpected common materials")
    for i,(k,z) in enumerate(sorted(allpairs.items()),1):
        a=keys["kew4"][k]
        ensure(a==keys["nuclear"][z] and a,"not a complete link")
        yield dict(pair=i,kew=k,nuclear=z,k=int(k[4:]),z=registry["nuclear"].position[z]+1,
                   identifiers=",".join(sorted(a)),same_literal=int(original.get(k)==z))


def prepare(folder,tmp,binary):
    roster=list(pairs())
    by_k={r["k"]:r["pair"] for r in roster}
    by_z={r["z"]:r["pair"] for r in roster}
    n=len(roster)
    occupancy=[Counter() for r in roster]
    results=[]
    path=tmp/"paired.in"
    with path.open("w",encoding="ascii") as stream:
        print(n,file=stream)
        for (idk,s),(idz,t) in zip(trees(PRIMARY),trees(folder),strict=True):
            ensure(idk==idz,"different or misordered locus")
            tips_k=parse_tree(s,20485)
            tips_z=parse_tree(t,9524,set())
            overlap=set()
            for c,r in zip(occupancy,roster,strict=True):
                x,y=r["k"] in tips_k,r["z"] in tips_z
                c[GROUPS[(not x)*2+(not y)]]+=1
                if x and y:
                    overlap.add(r["pair"])
            ensure(len(overlap)>=4,"too little shared evidence")
            a=restrict(s,{k:i for k,i in by_k.items() if i in overlap})
            b=restrict(t,{k:i for k,i in by_z.items() if i in overlap})
            left,right=set(),set()
            ensure(parse_tree(a,n,left)==parse_tree(b,n,right)==overlap and len(left)==len(overlap)-3,
                   "pair restriction changed terminals or binary tree")
            print(idk,a,b,file=stream)
            results.append(dict(locus=idk,tips=len(overlap),kew_paired=len(tips_k&by_k.keys()),
                    nuclear_paired=len(tips_z&by_z.keys()),common=len(left&right),
                    k_splits=len(left),z_splits=len(right),k_unique=len(left-right),z_unique=len(right-left),
                    k_sha256=sha256(a.encode()).hexdigest(),z_sha256=sha256(b.encode()).hexdigest()))
    ensure(len(results)==353,"expected 353 input genes")
    with path.open("rb") as f:
        raw=subprocess.check_output([str(binary)],stdin=f)
    for r,line in zip(results,raw.decode("ascii").splitlines(),strict=True):
        id_,*parts=line.split("\t")
        tips,same,conflict,star,full=map(int,parts)
        ensure(id_==r["locus"] and tips==r["tips"] and
               full==same+conflict+star==comb(tips,4) and (r["z_splits"]==tips-3)==(star==0)
               and (r["z_unique"]==0)==(conflict==0),"split and quartet counts disagree")
        r.update(same=same,conflict=conflict,unresolved=star,quartets=full,
                 conditional_same=format(same/(full-star),".15g") if full>star else "")
    for r,c in zip(roster,occupancy,strict=True):
        r.update({k:c[k] for k in GROUPS})
    return results,roster


def run(folder,tmp,binary,dest,baseline):
    results,roster=prepare(folder,tmp,binary)
    summary=summaries(results,roster)
    summary["inputs"]={k:check_file(root/"topologies.tsv.gz") for k,root in (("kew",PRIMARY),("z24",folder))}
    products={"loci.tsv":tsv(results),"materials.tsv":tsv(roster),"summary.json":dump(summary)}
    if dest:
        dest.mkdir()
    for name,content in products.items():
        if dest:
            (dest/name).write_bytes(content.encode())
        else:
            ensure((baseline/name).read_bytes()==content.encode(),"different paired-locus table "+name)
    print(dump(summary))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,help="default: check all four archived treatments")
    p.add_argument("--output",type=Path)
    p.add_argument("--binary",type=Path)
    args=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        binary=args.binary.resolve() if args.binary else tmp/"compare"
        if not args.binary:
            subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",str(HERE/"poly_agreement.cpp"),"-o",binary],
                           check=True)
        if args.panel:
            options=[k for k in PANELS if path(k).resolve()==args.panel.resolve()]
            ensure(options or args.output,"custom panel requires an output directory")
            run(args.panel,tmp,binary,args.output,DIR/PANELS[options[0]] if options else None)
        else:
            for k,sub in reversed(list(PANELS.items())):
                run(path(k),tmp,binary,args.output/sub if args.output else None,DIR/sub)
