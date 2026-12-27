"""Certify the exact minimum and enumerate choices independently of the mask solver.

Nine disjoint conflicting rooted triples imply at least nine masked units.
At that lower bound we have one tip to remove from each triple. Enumerate
every such choice and rule out any other incompatible restrictions.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import argparse
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tibo.systematics import DATA,rows,ensure
from tibo.systematics.tree import Index


def triple(t,a,b,c):
    return t.mrca((a,b))!=t.mrca((a,b,c))


def verify_full(first,second,whole,hidden):
    """Every remaining clade must be a union of complete children of its MRCA."""
    population=whole-hidden
    below={}
    for k in reversed(second.pre):
        sample=second.records[k]["sample"]
        below[k]=int(sample in population) if sample else sum(below[c] for c in second.children[k])
    for k in first.pre:
        if not first.children[k]:
            continue
        group=set(first.descendants(k))&population
        if len(group)<2:
            continue
        m=second.mrca(group)
        if below[m]==len(group):
            continue
        for c in second.children[m]:
            if below[c]<2:
                continue
            size=sum(s in group for s in second.descendants(c))
            if 0<size<below[c]:
                return False
    return True


def verify(folder,dense,original):
    first=Index(rows(dense))
    second=Index(rows(original))
    whole=first.leaf.keys()&second.leaf.keys()
    # Each row supplies a direct negative certificate, not an assumption about
    # whether all crossings have been found.
    triples={}
    reject=[]
    by=defaultdict(list)
    for r in rows(folder/"crossings.tsv"):
        cells=[set(r[k].split(",")) for k in ("both","first_only","second_only")]
        x,y,z=[min(s) for s in cells]
        full=set.union(*cells)
        ensure(full<=whole and len(full)==sum(map(len,cells)),"unknown or duplicate certificate")
        p=first.mrca((x,y))
        q=second.mrca((x,z))
        ensure(triple(first,x,y,z) and triple(second,x,z,y),"unverified conflicting triple")
        # A representative pair may lie below the intended cluster. Inspect every
        # ancestor until the entire block, on shared tips, is present.
        for tree,seed,target in [(first,p,cells[0]|cells[1]),(second,q,cells[0]|cells[2])]:
            ensure(any(set(tree.descendants(k))&whole==target for k in tree.path(seed)[::-1]),
                   "triple certificate does not extend to supporting block")
        triples.setdefault(r["component"],(x,y,z))
        reject.append(cells)
    ensure(len(set(t for group in triples.values() for t in group))==3*len(triples),
           "need disjoint lower-bound triples")
    for r in rows(folder/"minimum.tsv"):
        by[r["component"]].append(r["masked"])
        ensure(r["minimum"]=="1" and "," not in r["masked"],"expected one record per component")
    ensure(by.keys()==triples.keys(),"missing component")
    expected={frozenset(seq) for seq in product(*(by[k] for k in triples))}
    found=set()
    for values in product(*triples.values()):
        missing=frozenset(values)
        if any(all(s-missing for s in cells) for cells in reject):
            continue
        ensure(verify_full(first,second,whole,missing),"additional full crossing")
        found.add(missing)
    ensure(found and expected==found,"incomplete or non-minimal enumeration")
    print("lower bound",len(triples),"tested",3**len(triples),"compatible",len(found),
          "necessary",sorted(frozenset.intersection(*found)),"eligible",len(frozenset.union(*found)))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,default=ROOT/"build/angiosperms/dense")
    p.add_argument("--dense",type=Path,default=DATA/"dense/classification/hierarchy.tsv.gz")
    p.add_argument("--original",type=Path,default=DATA/"inference/hierarchy.tsv.gz")
    a=p.parse_args()
    verify(a.folder,a.dense,a.original)
