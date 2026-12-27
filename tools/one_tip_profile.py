"""Audit the position of one sample across disjoint subsets and individual genes.

The reference group is a set of tips in G10. The two-way comparison is
evaluated *after* scoring every legal reattachment of the focal sample.
"""
import argparse
from array import array
from math import comb,fsum
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from regraft import run,compile_cpp,move,insertion_edges
from topology_search import score,GENES,read_genes
from replay_inference import topology
from partition_search import splits
from tibo.systematics import tsv,rows,check_file,ensure,dump
from tibo.systematics.inferred import numeric

N=20475


def group(original,tip):
    old=numeric()
    block={int(v[4:]) for v in old.descendants(original)}
    ensure(tip in block and 3<=len(block)<N,"invalid original group")
    return sum(1<<(x-1) for x in block if x!=tip)


def label(m):
    parts=[]
    while m:
        i=(m&-m).bit_length()
        m&=m-1
        if parts and parts[-1][-1]+1==i:
            parts[-1][-1]=i
        else:
            parts.append([i,i])
    return ",".join(str(a) if a==b else f"{a}-{b}" for a,b in parts)


def read_values(tip):
    for i,line in enumerate(read_genes(GENES).splitlines(keepends=True)):
        locus,data=line.split()
        if re.search(rb"(?<![0-9])"+str(tip).encode()+rb"(?![0-9])",data):
            yield i,locus.decode(),line


def profile(binary,compare,tree,group_id,tip,output,tmp):
    base=topology(tree)
    clade=group(group_id,tip)
    stem=(1<<N)-1
    _,m=splits(base)
    allowed=[i for i in insertion_edges(base,tip) if m[base.pre[i-1]]&stem==m[base.pre[i-1]]]
    slices={i:m[base.pre[i-1]]&~(1<<(tip-1)) for i in allowed}
    ensure(len(set(slices.values()))==len(allowed)==2*N-3 and clade in slices.values(),
           "the remaining group is not a displayed clade on the reference")
    inside=[i for i,x in slices.items() if x&clade==x]
    outside=[i for i,x in slices.items() if x&clade!=x]
    ensure(len(inside)==2*clade.bit_count()-1 and outside,"group edge enumeration")
    observations=[]
    ledger={}
    old=None
    for i,gene,line in read_values(tip):
        table=tmp/"positions"
        item,=run(base,[tip],line,binary,table,ingroup=N)
        ensure(item["genes"]==1 and item["total"]==comb(line.count(b","),3),"coverage mismatch")
        if old is None:
            old=item["original_edge"]
        ensure(item["original_edge"]==old,"unstable edge labels")
        data=array("q",[0])*(len(base.pre)+1)
        with table.open() as f:
            for row in f:
                edge,value=map(int,row.split())
                data[edge]=value-item["from_pivot"]
        table.unlink()
        ensure(data[old]==0 and max(data[i] for i in allowed)==item["gain"],"wrong best edge")
        ledger[gene]=data
        inner=max(data[j] for j in inside)
        outer=max(data[j] for j in outside)
        observations.append(dict(index=i,locus=gene,fold=i%2,opportunities=item["total"],best_inside=inner,
            best_outside=outer,separate_gap=inner-outer,top_positions=item["best_count"]))
    ensure(len(ledger)==len(observations)>0,"missing loci")
    def report(name,values,num):
        a=max(values[i] for i in inside)
        b=max(values[i] for i in outside)
        left=[i for i in inside if values[i]==a]
        right=[i for i in outside if values[i]==b]
        x,y=left[0],right[0]
        return dict(test=name,genes=num,inside_gain=a,outside_gain=b,gap=a-b,
                    best_inside=x,best_outside=y,inside_ties=len(left),outside_ties=len(right),
                    inside_sister=label(slices[x]),outside_sister=label(slices[y]))
    results=[]
    normalized=[]
    for fold in ("all",0,1):
        use=[r for r in observations if fold=="all" or r["fold"]==fold]
        ensure(use,"empty fold")
        series=[ledger[x["locus"]] for x in use]
        sums=[sum(v) for v in zip(*series,strict=True)]
        summary=report(str(fold),sums,len(use))
        results.append(summary)
        # An opportunity-normalized sensitivity calculation with attached
        # denominators; the raw integer score is always the search objective.
        norm=[fsum(x/g["opportunities"] for x,g in zip(v,use,strict=True)) for v in zip(*series,strict=True)]
        normalized.append(report(str(fold),norm,len(use)))
        for r in use:
            gene=r["locus"]
            values=ledger[gene]
            r["contrast_all" if fold=="all" else "contrast_fold"]=values[summary["best_inside"]]-values[summary["best_outside"]]
            if len(use)>1:
                after=[a-b for a,b in zip(sums,values,strict=True)]
                results.append(report(str(fold)+".omit."+gene,after,len(use)-1))
    raw=b"".join(line for i,g,line in read_values(tip))
    start=score(base,compare,raw,mode="global")[2]
    tested={s[x] for s in results if "." not in s["test"] for x in ("best_inside","best_outside")}
    for edge in sorted(tested):
        shifted=score(move(base,tip,edge),compare,raw,mode="global")[2]
        for a,b in zip(start,shifted,strict=True):
            ensure(a[0]==b[0] and a[2]==b[2] and b[1]-a[1]==ledger[str(a[0])][edge],
                   "independent full-tree tally disagrees")
    meta=dict(reference=check_file(tree),group=group_id,remaining=label(clade),tip=tip,genes=check_file(GENES),
              observed=len(ledger),old=old,originally_inside=old in inside,inside=len(inside),
              outside=len(outside),checked=sorted(tested))
    output.mkdir()
    for key,items in (("counts",observations),("tests",results),("normalized",normalized)):
        (output/(key+".tsv")).write_text(tsv(items))
    (output/"summary.json").write_text(dump(meta))
    print(tree,[(r["test"],r["gap"]) for r in results if "." not in r["test"]],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tip",type=int,default=82)
    p.add_argument("--group",default="i10-n00065")
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("trees",type=Path,nargs="+")
    a=p.parse_args()
    with TemporaryDirectory() as d:
        tmp=Path(d)
        binary=tmp/"scan"
        compare=tmp/"agreement"
        compile_cpp(binary)
        subprocess.run(["c++","-std=c++17","-O3",str(HERE/"agreement.cpp"),"-o",compare],check=True)
        ensure(not a.output.exists(),"need a new directory")
        a.output.mkdir()
        for i,t in enumerate(a.trees):
            profile(binary,compare,t,a.group,a.tip,a.output/str(i),tmp)
