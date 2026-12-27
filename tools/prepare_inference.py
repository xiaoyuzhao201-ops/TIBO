"""Write an ASTRAL-IV input from numbered gene trees alone. No guide tree or species lookup."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from math import comb
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]
NUM=re.compile(rb"[0-9]+")
STANDARD=ROOT/"data/loci/topologies.tsv.gz"


def generate(source,destination,limit=None,split="all"):
    h=sha256()
    records=0
    covered=Counter()
    bound=0
    with gzip.open(source,"rb") as f,destination.open("xb") as out:
        if f.readline()!=b"locus\ttree\n":
            raise ValueError("topology header")
        for i,row in enumerate(f):
            if limit and i>=limit:
                break
            if split!="all" and i%2!=int(split):
                continue
            name,t=row.rstrip().split(b"\t")
            if not name.isdigit() or not t.endswith(b";"):
                raise ValueError("bad data")
            labels=NUM.findall(t)
            if len(set(labels))!=len(labels):
                raise ValueError("repeated gene leaf")
            covered.update(labels)
            bound+=comb(len(labels),4)
            record=NUM.sub(rb"x\g<0>",t)+b"\n"
            out.write(record)
            h.update(record)
            records+=1
    print("loci",records,"terminal union",len(covered),"range",min(covered.values()),max(covered.values()))
    print("quartet upper bound",bound,"sha256",h.hexdigest())
    if not limit and split=="all" and (records!=353 or set(covered)!={str(i).encode() for i in range(1,20486)}):
        raise ValueError("incomplete full ensemble")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--source",type=Path,default=STANDARD)
    p.add_argument("--limit",type=int,help="pilot only")
    p.add_argument("--split",choices=("0","1","all"),default="all",help="alternate topology order")
    arg=p.parse_args()
    generate(arg.source,arg.output,arg.limit,arg.split)
