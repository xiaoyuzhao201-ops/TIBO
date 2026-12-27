"""Re-optimize over the *fixed* final candidate set after removing loci.

One full panel, all leave-one-gene-out panels, complementary halves and
ten larger masks. Every run counts exactly how many maximizing trees use
each split. No count of trees is interpreted as a probability.
"""
from array import array
import argparse
from collections import Counter
import json
from math import comb
import mmap
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from replay_inference import ARCHIVE,ROUNDS,PIVOT,topology
from partition_search import restore,GENES,read_genes,ensure,check_file
from score_inferred import flowering,writer
from crown_series import latest
from tibo.systematics import rows,tsv

PRODUCTS=("searches.tsv","branches.tsv.gz","deviations.tsv.gz")
LABELS="FC-"


def resolve(arcs,values,removed):
    """Max-plus DP with tie counts in both directions. Weights use doubled units."""
    size=len(arcs)
    best=[0]*size
    counts=[1]*size
    child=[None]*size
    for k,options in enumerate(arcs):
        if not options:
            continue
        high=-1
        ways=0
        chosen=None
        for j,a,b in options:
            value=best[a]+best[b]+values[j]-removed[j]
            if value>high:
                high=value
                ways=counts[a]*counts[b]
                chosen=[(a,b)]
            elif value==high:
                ways+=counts[a]*counts[b]
                chosen.append((a,b))
        best[k]=high
        child[k]=chosen
        counts[k]=ways
    visits=[0]*size
    visits[-1]=1
    for k in reversed(range(size)):
        above=visits[k]
        if above and child[k]:
            for a,b in child[k]:
                visits[a]+=above*counts[b]
                visits[b]+=above*counts[a]
        visits[k]*=counts[k]
    ensure(best[-1]%2==0 and visits[-1]==counts[-1] and max(visits)==counts[-1],"invalid tied solution")
    return best[-1]//2,counts[-1],visits


def representative(space):
    """Trace rank zero using the first optimal child pair at each visited vertex."""
    selected={len(space.mask)-1}
    for i in reversed(range(len(space.mask))):
        if i in selected and space.winners[i]:
            selected.update(space.winners[i][0])
    ensure(len(selected)==2*space.n-3 and all(space.uses[i] for i in selected),
           "incomplete representative")
    return selected


def flatten(space):
    active=representative(space)
    arcs=[]
    values=[]
    used=[]
    for i,row in enumerate(space.values):
        item=[]
        for (a,b),value in row.items():
            j=len(values)
            values.append(value)
            if i in active and (a,b)==space.winners[i][0]:
                used.append(j)
            item.append((j,a,b))
        arcs.append(item)
    ensure(len(used)==space.n-2,"wrong number of selected arcs")
    return arcs,values,used


def panels(loci):
    yield "complete",()
    for i,x in enumerate(loci):
        yield "omit."+x,(i,)
    # Mask IDs state the omitted index modulo the indicated divisor,
    # with zero-based indices following genes.txt. Halves use kept indices.
    for s in (0,1):
        yield "keep.half."+str(s),tuple(range(1-s,len(loci),2))
    for s in range(10):
        yield "omit.tenth."+str(s),tuple(range(s,len(loci),10))


def analyze(space,table,archive,dest,expanded=False):
    ensure(sys.byteorder=="little" and array("Q").itemsize==8,"need little-endian 64-bit arrays")
    home=latest(archive) if expanded else archive/f"joint{ROUNDS}"
    ref=topology(home/"solution.nwk")
    _,inside=flowering(ref,series=11 if expanded else 10)
    node={space.lookup[m]:key for m,(key,_,_) in inside.items()}
    expected=list(rows(home/"scores.tsv" if expanded else archive/"fitted.tsv"))
    loci=[r["locus"] for r in expected]
    ensure(loci==(GENES.parent/"genes.txt").read_text().splitlines(),"wrong locus order")
    scan(space,table,dest,node,loci,expected)


def scan(space,table,dest,node,loci,expected):
    ensure(sys.byteorder=="little" and array("Q").itemsize==8,"unsupported per-gene table format")
    arcs,values,used=flatten(space)
    width=len(values)
    baseline={i for i in representative(space) if space.children[i] and i!=len(arcs)-1}
    ensure(baseline>=node.keys() and len(baseline)==space.n-3,"wrong focal universe")
    n=len(loci)
    source=memoryview(table).cast("Q")
    ensure(len(source)==n*width and n==space.genes,"unexpected weight matrix size")
    aggregate=[0]*width
    hits={k:[] for k in node}
    reports=[]
    def single(index):
        return source[index*width:(index+1)*width]
    # Verify every coordinate's sum and every fitted per-tree gene score.
    for i,report in enumerate(expected):
        line=single(i)
        ensure(sum(line[j] for j in used)==2*int(report["shared"]),"per-gene score mismatch")
        aggregate=[x+y for x,y in zip(aggregate,line,strict=True)]
    ensure(values==aggregate,"per-gene weights do not reconstruct the full panel")
    zero=[0]*width
    with writer(dest/PRODUCTS[2]) as changes:
        changes.writerow(["test","cluster","node","in_full","uses"])
        for num,(key,omitted) in enumerate(panels(loci)):
            if num%25==0:
                print(num,key,flush=True)
            if len(omitted)==1:
                weights=single(omitted[0])
            elif omitted:
                weights=zero
                for index in omitted:
                    weights=[x+y for x,y in zip(weights,single(index),strict=True)]
            else:
                weights=zero
            prev=space.optimum-sum(int(expected[i]["shared"]) for i in omitted)
            bound=space.twice//2-sum(int(expected[i]["total"]) for i in omitted)
            top,ways,visits=resolve(arcs,values,weights)
            ensure(prev<=top<=bound and sum(visits)==(2*space.n-3)*ways,"incorrect optimum")
            flags=Counter()
            for i,name in node.items():
                status="F" if visits[i]==ways else ("C" if visits[i] else "-")
                flags[status]+=1
                hits[i].append(status)
            delta=0
            for i,w in enumerate(visits):
                if not arcs[i] or i==len(arcs)-1:
                    continue
                if w!=(ways if i in baseline else 0):
                    changes.writerow([key,i,node.get(i,""),int(i in baseline),w])
                    delta+=1
            reports.append(dict(test=key,kept=n-len(omitted),total=bound,full_solution=prev,
                                optimum=top,gain=top-prev,solutions=ways,split_changes=delta,
                                forced=flags["F"],conditional=flags["C"],absent=flags["-"]))
    (dest/PRODUCTS[0]).write_text(tsv(reports),encoding="ascii")
    with writer(dest/PRODUCTS[1]) as detail:
        detail.writerow(["node","cluster","forced","conditional","absent","forced_in_halves",
                        "forced_in_tenths","loo","halves","tenths"])
        for k,states in hits.items():
            ensure(states[0]==("F" if space.uses[k]==space.counts[-1] else "C") and len(states)==1+n+12,"incomplete omission states")
            omitted="".join(states[1:n+1])
            halves="".join(states[n+1:n+3])
            tenths="".join(states[n+3:])
            detail.writerow([node[k],k,*(omitted.count(s) for s in LABELS),
                             halves.count("F"),tenths.count("F"),omitted,halves,tenths])
    print("forced in every one-locus deletion",sum(set(v[1:n+1])=={"F"} for v in hits.values()),
          "of",len(hits),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--matrix",type=Path,help="existing output of partition_search.py --individual")
    p.add_argument("--output",type=Path)
    p.add_argument("--expanded",action="store_true",help="use the G11 archive and its canonical optimum")
    args=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        if args.expanded:
            from boundary_space import recover
            space=recover(latest(args.archive),GENES)
        else:
            space=restore(args.archive/f"joint{ROUNDS}",GENES,PIVOT)
        matrix=args.matrix or tmp/"values"
        if not args.matrix:
            binary=tmp/"weights"
            subprocess.run(["c++","-O3","-Wall","-Wextra","-std=c++17",str(HERE/("rotations.cpp" if args.expanded else "partition_values.cpp")),
                            "-o",str(binary)],check=True)
            prior=space.values
            space.score(binary,read_genes(GENES),individual=matrix)
            ensure(space.values==prior,"uncached quartet counts changed")
        dest=args.output or tmp
        if args.output:
            dest.mkdir()
        with matrix.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as table:
            analyze(space,table,args.archive,dest,args.expanded)
        for name in PRODUCTS:
            got=check_file(dest/name)
            if not args.output:
                ensure(got==check_file(args.archive/"omissions"/name),"deletion result differs "+name)
            print(name,got)
