"""Deterministic pruning of published numeric unrooted trees, preserving polytomies."""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'tools')]
from tibo.locus_science import content,parse_tree
from tibo.systematics import rows,tsv,ensure,check_file,DATA
from score_loci import writer

TOKENS=re.compile(r"\d+|[()]")
FILES=("topologies.tsv.gz","manifest.tsv","outgroups.tsv")


def restrict(text,labels):
    """Map old ID -> new ID. Input must first pass the numeric Newick parser."""
    stack=[[]]
    for m in TOKENS.finditer(text):
        unit=m[0]
        if unit=="(":
            stack.append([])
        elif unit==")":
            group=stack.pop()
            if group:
                stack[-1].append(group if len(group)>1 else group[0])
        else:
            number=labels.get(int(unit))
            if number is not None:
                stack[-1].append(number)
    ((root,),)=stack
    ensure(type(root)==list,"insufficient retained tips")
    if len(root)==2:
        left,right=root
        if isinstance(left,list):
            root=left+[right]
        else:
            ensure(isinstance(right,list),"fewer than three retained tips")
            root=[left]+right
    ensure(len(root)>=3,"unrooted arity")
    queue=[root]
    out=[]
    while queue:
        item=queue.pop()
        if isinstance(item,list):
            out.append("(")
            queue.append(")")
            for j in range(len(item)-1,-1,-1):
                queue.append(item[j])
                if j:
                    queue.append(",")
        else:
            out.append(str(item))
    return "".join(out)+";"


def restrict_splits(splits,tips):
    """Induce bipartitions on surviving labels. Reorient to the new smallest label."""
    mask=sum(1<<(i-1) for i in tips)
    one=mask&-mask
    result=set()
    for branch in splits:
        v=branch&mask
        if v&one:
            v^=mask
        if 2<=v.bit_count()<=len(tips)-2:
            result.add(v)
    return result


def trees(folder):
    return content(folder/"topologies.tsv.gz","locus\ttree")


def derive(source,subset,dest,n=9512):
    other=list(rows(source/"outgroups.tsv"))
    ensure(other==list(rows(subset/"outgroups.tsv")),"incompatible exterior labels")
    (dest/"outgroups.tsv").write_bytes((source/"outgroups.tsv").read_bytes())
    bound=n+len(other)
    records=[]
    with writer(dest/"topologies.tsv.gz") as output:
        output.writerow(["locus","tree"])
        for (key,whole),(k,reduced) in zip(trees(source),trees(subset),strict=True):
            original,after,pruned=set(),set(),set()
            a=parse_tree(whole,bound,original)
            b=parse_tree(reduced,bound,after)
            ensure(key==k and b<=a and len(b)>=4,"source and subset must be paired by locus")
            result=restrict(whole,{i:i for i in b})
            present=parse_tree(result,bound,pruned)
            ensure(present==b and pruned==restrict_splits(original,b) and after<=pruned,
                   "wrong restriction or novel split on contraction")
            output.writerow([key,result])
            payload=(result+"\n").encode("ascii")
            inside=sum(i<=n for i in b)
            records.append(dict(locus=key,file=f"induced-g{key}.nwk",bytes=len(payload),
                sha256=sha256(payload).hexdigest(),tips=len(b),reference=inside,external=len(b)-inside,
                internal=len(pruned),unresolved=len(b)-3-len(pruned),omitted=len(a)-len(b),
                source_sha256=sha256(whole.encode("ascii")).hexdigest(),
                selector_sha256=sha256(reduced.encode("ascii")).hexdigest()))
    ensure(len(records)==len({r["locus"] for r in records}) and records,"unexpected gene register")
    (dest/"manifest.tsv").write_bytes(tsv(records).encode("ascii"))
    print("paired",len(records),"retained",sum(r["tips"] for r in records),
          "omitted",sum(r["omitted"] for r in records),"multifurcations",sum(r["unresolved"] for r in records))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,default=DATA/"z24-raw")
    p.add_argument("--subset",type=Path,default=DATA/"z24-loci")
    p.add_argument("--output",type=Path)
    args=p.parse_args()
    with TemporaryDirectory() as temp:
        dest=args.output or Path(temp)
        if args.output:
            dest.mkdir()
        derive(args.source,args.subset,dest)
        for name in FILES:
            got=check_file(dest/name)
            if not args.output:
                ensure(check_file(DATA/"z24-retained"/name)==got,"changed derived file "+name)
            print(name,got)
