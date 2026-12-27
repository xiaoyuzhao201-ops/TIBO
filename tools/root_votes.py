"""Every root edge, using one and only one external observation per quartet.

Gene-level and exterior-level omissions are distinct stress tests. The rest
of a fitted ingroup is fixed throughout each census. No species names enter.
"""
import argparse
from array import array
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from math import comb
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from topology_search import Topology,adjacency,GENES,read_genes
from restrict_loci import restrict
from tibo.systematics import rows,dump,tsv,ensure,check_file
from score_loci import writer

COUNT=20475
OUTSIDE=10


def project(file,n=COUNT):
    """Add an inert writing root if the input is already ingroup-only."""
    text=file.read_text().strip()
    adj=adjacency(text)
    leaves=sum(i>0 for i in adj)
    if leaves==n:
        t=Topology(adj,1)
        # graft the artificial pivot at the x1 edge, keeping x1
        k=min(adj)-1
        old=t.root
        adj[old][adj[old].index(1)]=k
        adj[k]=[1,old,n+1]
        adj[1]=[k]
        adj[n+1]=[k]
        return Topology(adj,n+1)
    ensure(leaves==n+OUTSIDE,"unexpected number of exterior records")
    numeric=restrict(text.replace("x",""),{i:i for i in range(1,n+2)})
    t=Topology(adjacency(re.sub(r"([0-9]+)",r"x\g<1>",numeric)),n+1)
    ensure(t.n==n+1,"incomplete ingroup")
    return t


def evaluate(ref,binary,tmp,genes=GENES,n=COUNT,q=OUTSIDE):
    table=tmp/"matrix"
    data=(str(n+q)+" "+str(len(ref.spec))+"\n"+"".join(f"{p} {k}\n" for p,k in ref.spec)).encode()
    info=subprocess.check_output([binary,table],input=data+read_genes(genes)).decode()
    logs=[tuple(map(int,line.split())) for line in info.splitlines()]
    ensure(array("q").itemsize==8 and table.stat().st_size==len(logs)*8*(len(ref.spec)+1),"truncated root grid")
    return table,logs


def reduced(t):
    """Number the unrooted edges once, combining both arcs at the arbitrary root."""
    return [i for i,(parent,label) in enumerate(t.spec,1) if parent!=1]


def masks(t):
    order={}
    for k in reversed(t.pre):
        order[k]=(1<<(k-1)) if k>0 else sum(order[j] for j in t.children[k])
    return order


def split(t,edge,code):
    all_tips=code[t.root]
    s=code[t.pre[edge-1]] if edge!=1 else code[t.children[t.root][0]]
    return min((s,s^all_tips),key=lambda m:(m.bit_count(),m))


def profiles(file,ref,survey):
    with file.open("rb") as stream:
        for item in survey:
            cell=array("q")
            cell.fromfile(stream,len(ref.spec)+1)
            yield item,cell


def encode(values):
    return ",".join(map(str,values))


def winners(data,ids):
    high=max(data[i] for i in ids)
    return [i for i in ids if data[i]==high]


def packed(ids):
    return ",".join(str(i) for i in ids)


def sum_vectors(vectors):
    it=iter(vectors)
    result=list(next(it))
    for vec in it:
        result=[x+y for x,y in zip(result,vec,strict=True)]
    return result
def census(table,t,logs,manifest=None):
    ids=reduced(t)
    slots=len(t.spec)+1
    genes=defaultdict(list)
    by=defaultdict(list)
    scale=1<<35
    sums=defaultdict(lambda:[0]*slots)
    precision=defaultdict(lambda:[0]*slots)
    counts=Counter()
    totals=Counter()
    for j,((gene,s,n,high,low),arr) in enumerate(profiles(table,t,logs)):
        genes[gene].append(j)
        by[s].append(j)
        totals[s]+=n
        counts[s]+=1
        sums[s]=[x+y for x,y in zip(sums[s],arr,strict=True)]
        precision[s]=[x+((y*scale)//n) for x,y in zip(precision[s],arr,strict=True)]
    all_scores=sum_vectors(sums.values())
    all_bounds=sum_vectors(precision.values())
    def corrected(data,terms):
        peak=max(data[i] for i in ids)
        close={i:0 for i in ids if data[i]+len(terms)>peak}
        if len(close)>1:
            with table.open("rb") as src:
                for k in terms:
                    for i in close:
                        src.seek((k*slots+i)*8)
                        value=int.from_bytes(src.read(8),sys.byteorder,signed=True)
                        close[i]+=Fraction(value,logs[k][2])
        return winners(close,close)
    root=winners(all_scores,ids)
    individual=[]
    terms={1,*root}
    for s in sorted(sums):
        best=winners(sums[s],ids)
        norm=corrected(precision[s],by[s])
        deleted=winners([x-y for x,y in zip(all_scores,sums[s],strict=True)],ids)
        terms.update(best+norm+deleted)
        individual.append(dict(tip=s,genes=counts[s],quartets=totals[s],best=packed(best),
            gain=sums[s][best[0]],normalized=packed(norm),without=packed(deleted)))
    mean=corrected(all_bounds,range(len(logs)))
    terms.update(mean)
    odd_even=[[0]*slots for _ in range(2)]
    omissions=[]
    with table.open("rb") as src:
        roster={int(r["locus"]):i for i,r in enumerate(manifest if manifest is not None else rows(GENES.parent/"manifest.tsv"))}
        for g,subset in genes.items():
            def partial():
                for k in subset:
                    src.seek(k*slots*8)
                    arr=array("q")
                    arr.fromfile(src,slots)
                    yield arr
            scores=sum_vectors(partial())
            parity=roster[g]%2
            odd_even[parity]=[x+y for x,y in zip(odd_even[parity],scores,strict=True)]
            removed=winners([x-y for x,y in zip(all_scores,scores,strict=True)],ids)
            terms.update(removed)
            omissions.append(dict(locus=g,samples=len(subset),best_without=packed(removed),
                changed=int(removed!=root),disjoint=int(not set(removed)&set(root))))
    halves=[winners(arr,ids) for arr in odd_even]
    for group in halves:
        terms.update(group)
    joint=dict(genes=len(genes),observations=len(logs),quartets=sum(totals.values()),root=root,
        maximum=all_scores[root[0]],normalized=mean,halves=halves,
        omitted_locus_changes=sum(r["changed"] for r in omissions),
        omitted_exterior_changes=sum(r["without"]!=packed(root) for r in individual))
    return joint,individual,omissions,sorted(terms),sums,all_scores
def publish(file,dest,tmp,binary,*,n=COUNT,genes=GENES,manifest=None):
    ref=project(file,n)
    code=masks(ref)
    ordered=reduced(ref)
    ensure(len(ordered)==2*n-3 and len({split(ref,j,code) for j in ordered})==len(ordered),
           "duplicate root candidates")
    matrix,logs=evaluate(ref,binary,tmp,genes,n)
    manifest=list(manifest if manifest is not None else rows(genes.parent/"manifest.tsv"))
    observed=Counter(k for k,s,n,h,l in logs)
    counts={int(r["locus"]):comb(int(r["flowering"]),3) for r in manifest}
    ensure(all(observed[int(r["locus"])]==int(r["external"]) for r in manifest)
           and all(counts[k]==n and 0<=high<=n and -n<=low<=0 for k,s,n,high,low in logs),
           "inconsistent root score census")
    print("cells",len(logs)*len(ordered),"observations",len(logs),flush=True)
    joint,individual,omitted,terms,sums,total=census(matrix,ref,logs,manifest)
    def tipset(j):
        v=split(ref,j,code)
        tips=[]
        while v:
            bit=v&-v
            tips.append(bit.bit_length())
            v-=bit
        return tips
    joint.update(input=check_file(file),genes_sha256=check_file(genes),edges=len(ordered),
        procedure="one-exterior-1",zero_at=1,source_pivot=ref.anchor,reference_sha256=sha256(ref.encode()).hexdigest())
    print(dump(joint),flush=True)
    dest.mkdir()
    (dest/"summary.json").write_text(dump(joint))
    (dest/"individual.tsv").write_text(tsv(individual))
    (dest/"omissions.tsv").write_text(tsv(omitted))
    (dest/"positions.tsv").write_text(tsv(dict(root=j,tip_count=len(tipset(j)),terminals=encode(tipset(j))) for j in terms))
    (dest/"reference.nwk").write_text(ref.newick()+"\n")
    with writer(dest/"scores.tsv.gz") as f:
        f.writerow(["root","split_sha256","size","sum",*sorted(sums)])
        for j in ordered:
            m=split(ref,j,code)
            digest=sha256(m.to_bytes((n+7)//8,"little")).hexdigest()
            f.writerow([j,digest,m.bit_count(),total[j],*(sums[k][j] for k in sorted(sums))])
    with writer(dest/"observations.tsv.gz") as f:
        f.writerow(["locus","tip","total","best","worst",*terms])
        for meta,values in profiles(matrix,ref,logs):
            f.writerow([*meta,*(values[j] for j in terms)])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tree",type=Path)
    p.add_argument("--binary",type=Path)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--output",type=Path)
    g.add_argument("--verify",type=Path)
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        exe=a.binary.resolve() if a.binary else tmp/"roots"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-Wall","-Wextra","-O3",str(HERE/"root_votes.cpp"),"-o",exe],
                           check=True)
        dest=a.output or tmp/"audit"
        publish(a.tree,dest,tmp,exe)
        if a.verify:
            for src in sorted(dest.iterdir()):
                ensure(check_file(src)==check_file(a.verify/src.name),"changed rooting result "+src.name)
