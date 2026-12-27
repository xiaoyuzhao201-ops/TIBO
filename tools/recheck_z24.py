"""Reproduce author branch annotations from the 353 published Z24 topologies.

Reinsert the actual three-tip gymnosperm side solely to audit the crown's
incoming split. It is not an ingroup edge and remains outside the panel.
"""
import argparse
from collections import Counter
from math import fsum,prod,log
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path[:0]=[str(ROOT),str(HERE)]
from tibo.systematics import DATA,GEN,rows,tsv,dump,ensure,check_file
from tibo.systematics.tree import Index
from tibo.systematics.loci import sides
from tibo.systematics.panels import summary
from tibo.locus_science import content
from audit_astral import posterior,audit
from score_panels import RECORD

SMALL=("s17419","s18137","s18215")
DEFAULT=DATA/"z24-loci"
DEST=DATA/"z24-audit"


def original(file):
    from extract_global import parse,ORIGINAL
    from extract_z24_loci import reference,OUT
    lookup,_=reference()
    with ZipFile(file) as z:
        nodes,tips,_,root=parse(z.read(ORIGINAL).decode(),{code:code for code in lookup})
    below=[]
    stem=None
    for k,c in enumerate(nodes):
        members={tips[k]} if not c else set().union(*(below[j] for j in c))
        below.append(members)
        if members==OUT.keys():
            stem=k
    ensure(stem is not None and below[nodes[stem][1]]==set(SMALL),"external side mismatch")
    crown,=[k for k,v in enumerate(nodes) if stem in v]
    t=Index(rows(GEN/"nuclear.tsv.gz"))
    x,y=nodes[crown]
    ensure(y==stem and t.descendants(t.children[t.root][1])==[tips[x]],"source sister mismatch")
    print("verified external side and orientation in",ORIGINAL)


def outer(t,folder,tmp,binary):
    tips={r["label"]:int(r["tip"]) for r in rows(folder/"outgroups.tsv")}
    c1,c2,c3=(tips[s] for s in SMALL)
    # root has children (crown,C). D is the remaining nine external samples.
    # Internal structure of C is ignored. It never enters the four-way counts.
    stream=tmp/"outer"
    ids={k:i for i,k in enumerate(t.pre,2)}
    offset=len(t.pre)+2
    with stream.open("w") as out:
        print(9524,len(t.pre)+1+5,file=out)
        print(0,0,file=out)
        for k in t.pre:
            tip=t.records[k]["sample"]
            print(ids.get(t.parent[k],1),t.position[tip]+1 if tip else 0,file=out)
        for edge in [(1,0),(offset,c1),(offset,0),(offset+2,c2),(offset+2,c3)]:
            print(*edge,file=out)
        for key,line in content(folder/"topologies.tsv.gz","locus\ttree"):
            print(key,line,file=out)
    cells=tmp/"cells"
    with stream.open("rb") as f,cells.open("wb") as out:
        subprocess.run([str(binary)],stdin=f,stdout=out,check=True)
    stride=9513*RECORD.size
    ensure(cells.stat().st_size==stride*353,"wrong dimensions")
    with cells.open("rb") as f:
        parts=[]
        for j in range(353):
            f.seek(j*stride)
            parts.append(RECORD.unpack(f.read(RECORD.size)))
    return parts


def compare(node,original,stats,second,qc,root):
    third="bc" if second=="ac" else "ac"
    f=[float(stats["f_"+k]) for k in ("ab",second,third)]
    m=int(stats["decisive"])
    n=fsum(f)
    if abs(n-m)<=1e-11:
        n=float(m)
    ensure(0<n<=m+1e-9,"zero or invalid effective size")
    q=[x/n for x in f]
    pp=posterior(f,n)
    length=max(0.,-log(1.5*(1-f[0]/(n+1))))
    def absdiff(kind,values):
        return max(abs(float(original[kind+str(i)])-v) for i,v in enumerate(values,1))
    ensure(qc==int(original["QC"]),"wrong QC "+node)
    fmt=lambda x:format(x,".15g")
    return dict(node=node,scope="stem" if root else "interior",qc=qc,q2=second.upper(),covered=m,
        uninformative=int(stats["only_unresolved"]),effective=fmt(n),f1=fmt(f[0]),f2=fmt(f[1]),f3=fmt(f[2]),
        q1=fmt(q[0]),q2_ratio=fmt(q[1]),q3_ratio=fmt(q[2]),pp1=fmt(pp[0]),length=fmt(length),
        delta_f=fmt(absdiff("f",f)),delta_en=fmt(abs(float(original["EN"])-n)),
        delta_q=fmt(absdiff("q",q)),delta_pp=fmt(absdiff("pp",pp)),
        delta_length=fmt(abs(float(original["length"])-length)),
        swapped_q_error=fmt(absdiff("q",[q[0],q[2],q[1]])),
        posterior_zero_differences=sum((p==0)!=(float(original["pp"+str(i)])==0) for i,p in enumerate(pp,1)))


def run(folder,scores,binary,tmp):
    direction={r["node"]:r["q2"].lower() for r in audit()}
    t=Index(rows(GEN/"nuclear.tsv.gz"))
    root=t.root
    cells=outer(t,folder,tmp,binary)
    stats=summary(root,cells)
    a,b=t.children[root]
    ensure(t.n(a)==9511 and t.n(b)==1,"crown child order changed")
    # Kew drawing retains left then right at the old external stem. The
    # second child C is grouped with its original sister B to define q2.
    result=[compare(root,t.records[root],stats,"bc",9511*3*9,True)]
    keys=[k for k in t.pre if k!=root and t.children[k]]
    for k,r in zip(keys,rows(scores/"evidence.tsv.gz"),strict=True):
        ensure(k==r["node"] and r["genes"]=="353","unexpected Z24 row")
        i,j,s,p=sides(t,k)
        qc=t.n(i)*t.n(j)*t.n(s)*(9524-t.n(p))
        result.append(compare(k,t.records[k],r,direction.get(k,"bc"),qc,False))
    labels=[k for k in result[0] if k.startswith("delta_")]
    report=dict(edges=len(result),internal=len(result)-1,
        maximum={k:max(float(r[k]) for r in result) for k in labels},
        above_1e_9={k:sum(float(r[k])>1e-9 for r in result) for k in labels},
        q2=dict(Counter(r["q2"] for r in result)),
        opposite_assignment_also_matches=sum(float(r["swapped_q_error"])<=1e-9 for r in result),
        posterior_zero_differences=sum(r["posterior_zero_differences"] for r in result),
        gene_trees=check_file(folder/"topologies.tsv.gz"),matrix=check_file(scores/"evidence.tsv.gz"))
    print(dump(report))
    yield "audit.tsv",tsv(result)
    yield "summary.json",dump(report)
    names=[r["locus"] for r in rows(folder/"manifest.tsv")]
    fields=("a","b","c","d","ab","ac","bc","u")
    yield "external.tsv",tsv(dict(locus=l,**dict(zip(fields,c,strict=True))) for l,c in zip(names,cells,strict=True))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees",type=Path,help="optional original Z24 Trees.zip to verify external labels")
    p.add_argument("--panel",type=Path,default=DEFAULT)
    p.add_argument("--scores",type=Path)
    p.add_argument("--binary",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.trees:
        original(a.trees)
    with TemporaryDirectory() as d:
        tmp=Path(d)
        if a.output:
            a.output.mkdir()
        binary=a.binary.resolve() if a.binary else tmp/"poly"
        if not a.binary:
            subprocess.run(["c++","-std=c++17","-O3","-Wall","-Wextra",str(HERE/"polytomy.cpp"),"-o",binary],
                           check=True)
        for name,data in run(a.panel,a.scores or a.panel,binary,tmp):
            if a.output:
                (a.output/name).write_bytes(data.encode())
            else:
                ensure((DEST/name).read_bytes()==data.encode(),"changed author annotation check "+name)
