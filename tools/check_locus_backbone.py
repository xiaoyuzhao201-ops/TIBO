"""G9: reconstruct every decision from exact rational counts and independent G5 joins."""
import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_registered import DATA, GEN, PEERS, aliases, normalize, join, read, keys, projected, single, Tree


def classification():
    base=Tree(DATA/"kew4/kew4.tsv.gz")
    archive,codes=aliases()
    def sampled(s):
        path=(DATA/"kew4" if s=="kew4" else GEN)/(s+"_samples.tsv.gz")
        return normalize(keys(s,path),s,path,archive,codes)
    left=sampled("kew4")
    crossed=set()
    shared=set()
    for study in PEERS:
        right=Tree(GEN/(study+".tsv.gz"))
        pairs,_=join(left,sampled(study))
        for edge,status in projected(base,right,pairs).items():
            (crossed if status=="conflict" else shared).add(edge)
    eligible,robust=set(),set()
    population=set(base.parent)-base.tip.keys()-{base.root}
    for edge,line in read(DATA/"loci/quartets.tsv.gz","node","ordered_counts"):
        population.remove(edge)
        fractions=[]
        parts=line.split(";")
        assert len(parts)==353
        for entry in parts:
            a,b,c,d,ab,ac,bc=map(int,entry.split(","))
            total=a*b*c*d
            assert total==ab+ac+bc and min(a,b,c,d,ab,ac,bc)>=0
            if total:
                fractions.append(Fraction(ab,total))
        if not fractions:
            continue
        total=sum(fractions)
        if total*2>len(fractions):
            eligible.add(edge)
        if len(fractions)>1 and 2*(total-max(fractions))>len(fractions)-1:
            robust.add(edge)
    assert not population and robust<=eligible
    stable=robust-crossed
    print("exact majority",len(eligible),"robust",len(robust),"full",len(eligible-crossed),
          "final",len(stable),"shared",len(stable&shared),"other",len(stable-shared))
    return base,stable,eligible-crossed,crossed


def verify(base,stable,full,crossed,compare):
    fixed={k:(x,y,t) for k,x,y,t in read(DATA/"loci/hierarchy.tsv.gz","source","id","parent","sample")}
    registry=single(read(DATA/"reference/registry4.tsv.gz","sample","id"))
    assert fixed.keys()==stable|{base.root}|base.tip.keys()
    for k,(x,y,t) in fixed.items():
        p=base.parent[k]
        while p and p not in fixed:
            p=base.parent[p]
        assert y==(fixed[p][0] if p else "")
        if k in base.tip:
            assert x==t==registry[base.tip[k]]
        else:
            lo,hi,_=base.bounds[k]
            digest=sha256("\0".join(sorted(registry[v] for v in base.samples[lo:hi+1])).encode()).hexdigest()
            assert not t and x=="tbc"+digest[:20]
    if compare:
        path=DATA.parent/"build/angiosperms/locus"
        old=set(base.parent)
        for k,final,majority,conflict in read(path/"branches.tsv","node","retained","full_retained","conflict"):
            old.remove(k)
            assert bool(int(final))==(k in fixed)
            assert bool(int(majority))==(k in full or k in base.tip or k==base.root)
            assert bool(int(conflict))==(k in crossed)
        assert not old
        assert set(i for i, in read(path/"one-locus.tsv","node"))==full-stable
    print("hierarchy, identities and parents",len(fixed),"verified", "decision tables" if compare else "")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare",action="store_true")
    verify(*classification(),p.parse_args().compare)
